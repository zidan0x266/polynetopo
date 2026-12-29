"""Periodic hydrogen-bond network topology and percolation analysis.

Constructs a molecule-level graph of non-covalent hydrogen bonds from atomic
coordinates in a 3D orthorhombic periodic box, separating:

- donor functional-group labels (e.g. ``"NH"``, ``"OH"``),
- intramolecular loops (donor and acceptor on the same molecule) vs.
  intermolecular chain bridges (donor and acceptor on distinct molecules),
- giant connected component fraction ``p_inf``, cluster susceptibility ``chi``,
  mean intermolecular neighbor degree, and bridge multiplicity,
- exact periodic boundary percolation (wrapped axes and periodic dimension) via BFS
  image vectors.

``percolation_dimension`` is the largest number of linearly independent periods in any
single cluster: 0 (no wrapping), 1 (string), 2 (sheet) or 3 (network spanning the box in
three dimensions). A cluster with dimension 3 is the gel-point criterion of Livraghi et al.,
J. Chem. Theory Comput. 2021, 17, 6449 (doi:10.1021/acs.jctc.1c00423), applied here to
hydrogen-bonded molecules. ``percolates_pbc`` and ``percolation_axes`` do not show this: one
chain along the box diagonal wraps all three axes but has dimension 1. The value describes
one frame. Hydrogen bonds are transient, so dimension 3 in a frame is not evidence of a
permanent gel, and the conversion at which it first appears depends on the box size.

Molecules split across periodic boundaries can be reconstructed from their
covalent bond graph via :func:`unwrap_molecules` before analysis; this prevents
spurious image-shift mismatches when computing periodic percolation, including its dimension.

The resulting intermolecular bridge graph can be converted to a
:class:`graph_analysis.PolymerNetwork` via :meth:`HBondResult.to_polymer_network`
to feed supramolecular / physically crosslinked networks into the rest of
polynetopo's topology pipeline.
"""

from __future__ import annotations

from collections import defaultdict, deque
from collections.abc import Mapping, Sequence
from dataclasses import dataclass

import networkx as nx
import numpy as np
from numpy.typing import NDArray

from .network import PolymerNetwork

FloatArray = NDArray[np.float64]
IntArray = NDArray[np.int64]


def _minimum_image_and_shift(
    delta_xyz: FloatArray,
    box_lengths: FloatArray,
) -> tuple[FloatArray, IntArray]:
    """Orthorhombic minimum-image displacement and integer PBC shift."""
    shifts = np.rint(delta_xyz / box_lengths).astype(np.int64)
    return delta_xyz - shifts * box_lengths, shifts


def _is_independent_period(
    basis: Sequence[tuple[int, int, int]], period: tuple[int, int, int]
) -> bool:
    """Whether ``period`` is linearly independent of ``basis`` (exact integer arithmetic).

    ``basis`` must hold at most three linearly independent vectors.
    """
    if len(basis) == 3:
        return False
    if not basis:
        return any(period)
    a = basis[0]
    b = period if len(basis) == 1 else basis[1]
    cross = (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )
    if len(basis) == 1:
        return any(cross)
    return cross[0] * period[0] + cross[1] * period[1] + cross[2] * period[2] != 0


def unwrap_molecules(
    coordinates: FloatArray,
    bonds: IntArray,
    box_lengths: FloatArray,
) -> FloatArray:
    """Reconstruct whole molecules across an orthorhombic periodic box via BFS over bonds.

    Each connected component of ``bonds`` is traversed from its lowest-index atom,
    shifting every bonded neighbor into the minimum-image copy adjacent to its
    parent. Atoms not present in ``bonds`` are copied unchanged.

    Parameters
    ----------
    coordinates:
        Array of shape ``(n_atoms, 3)`` in arbitrary consistent length units.
    bonds:
        Zero-based covalent bond index pairs of shape ``(n_bonds, 2)``.
    box_lengths:
        Strictly positive orthorhombic box lengths ``(Lx, Ly, Lz)``.

    Returns
    -------
    FloatArray
        New ``(n_atoms, 3)`` array with every covalently bonded molecule made whole.
    """
    coords = np.array(coordinates, dtype=np.float64, copy=True)
    box = np.asarray(box_lengths, dtype=np.float64)
    bond_arr = np.asarray(bonds, dtype=np.int64)

    if coords.ndim != 2 or coords.shape[1] != 3 or not np.isfinite(coords).all():
        raise ValueError("coordinates must be a finite (n_atoms, 3) array")
    if box.shape != (3,) or not np.isfinite(box).all() or np.any(box <= 0.0):
        raise ValueError("box_lengths must be a finite, strictly positive (3,) array")
    if bond_arr.size == 0:
        return coords
    if bond_arr.ndim != 2 or bond_arr.shape[1] != 2:
        raise ValueError("bonds must have shape (n_bonds, 2)")
    n_atoms = coords.shape[0]
    if bond_arr.min() < 0 or bond_arr.max() >= n_atoms:
        raise ValueError("bond atom index outside [0, n_atoms)")

    adj: list[list[int]] = [[] for _ in range(n_atoms)]
    for u, v in bond_arr:
        iu, iv = int(u), int(v)
        if iu != iv:
            adj[iu].append(iv)
            adj[iv].append(iu)

    visited = np.zeros(n_atoms, dtype=bool)
    for root in range(n_atoms):
        if visited[root] or not adj[root]:
            continue
        visited[root] = True
        queue: deque[int] = deque([root])
        while queue:
            u = queue.popleft()
            pos_u = coords[u]
            for v in adj[u]:
                if visited[v]:
                    continue
                visited[v] = True
                delta = coords[v] - pos_u
                coords[v] -= np.rint(delta / box) * box
                queue.append(v)

    return coords


@dataclass(frozen=True, slots=True)
class HBondConfig:
    """Geometric hydrogen-bond detection criteria (consistent with coordinate length units)."""

    r_da_cut: float = 3.5
    angle_dha_min_deg: float = 150.0

    def __post_init__(self) -> None:
        if not np.isfinite(self.r_da_cut) or self.r_da_cut <= 0.0:
            raise ValueError("r_da_cut must be finite and strictly positive")
        if not np.isfinite(self.angle_dha_min_deg) or not (0.0 <= self.angle_dha_min_deg <= 180.0):
            raise ValueError("angle_dha_min_deg must lie in [0, 180]")


@dataclass(frozen=True, slots=True)
class HBondSiteSpec:
    """Zero-based donor ``(D, H)`` pairs (grouped by label) and acceptor atom indices."""

    donors: dict[str, IntArray]
    acceptors: IntArray

    def __post_init__(self) -> None:
        normalized_donors: dict[str, IntArray] = {}
        for label, pairs in self.donors.items():
            arr = np.asarray(pairs, dtype=np.int64)
            if arr.size == 0:
                arr = np.empty((0, 2), dtype=np.int64)
            elif arr.ndim != 2 or arr.shape[1] != 2:
                raise ValueError(f"donor group {label!r} must have shape (n_donors, 2)")
            else:
                arr = np.array(arr, dtype=np.int64, copy=True)
            arr.setflags(write=False)
            normalized_donors[str(label)] = arr

        acc = np.asarray(self.acceptors, dtype=np.int64).reshape(-1)
        acc = np.array(acc, dtype=np.int64, copy=True)
        acc.setflags(write=False)

        object.__setattr__(self, "donors", normalized_donors)
        object.__setattr__(self, "acceptors", acc)

    @classmethod
    def from_repeated_molecule(
        cls,
        n_molecules: int,
        atoms_per_molecule: int,
        local_donors: Mapping[str, Sequence[tuple[int, int]]],
        local_acceptors: Sequence[int],
    ) -> HBondSiteSpec:
        """Expand single-molecule local donor/acceptor indices across ``n_molecules`` identical copies."""
        if n_molecules < 0 or atoms_per_molecule <= 0:
            raise ValueError("n_molecules must be >= 0 and atoms_per_molecule must be > 0")

        offsets = np.arange(n_molecules, dtype=np.int64) * atoms_per_molecule
        donors: dict[str, IntArray] = {}
        for label, local_pairs in local_donors.items():
            if not local_pairs:
                donors[str(label)] = np.empty((0, 2), dtype=np.int64)
                continue
            lp = np.asarray(local_pairs, dtype=np.int64)
            if lp.ndim != 2 or lp.shape[1] != 2:
                raise ValueError(f"local_donors[{label!r}] must have shape (k, 2)")
            if lp.min() < 0 or lp.max() >= atoms_per_molecule:
                raise ValueError(f"local_donors[{label!r}] index outside [0, {atoms_per_molecule})")
            donors[str(label)] = (offsets[:, None, None] + lp[None, :, :]).reshape(-1, 2)

        la = np.asarray(local_acceptors, dtype=np.int64).reshape(-1)
        if la.size and (la.min() < 0 or la.max() >= atoms_per_molecule):
            raise ValueError(f"local_acceptors index outside [0, {atoms_per_molecule})")
        acceptors = (offsets[:, None] + la[None, :]).reshape(-1) if la.size else np.empty(0, dtype=np.int64)
        return cls(donors=donors, acceptors=acceptors)


@dataclass(frozen=True, slots=True)
class HBondResult:
    """Frame-level hydrogen-bond partitioning, cluster topology, and PBC percolation metrics.

    ``percolates_pbc`` is true if any cluster wraps the box, and ``percolation_axes`` marks the
    axes wrapped by at least one cluster. ``percolation_dimension`` (0 to 3) is the largest
    number of linearly independent periods in any single cluster; only 3 means a network that
    spans the box in three dimensions.
    """

    n_molecules: int
    molecule_ids: IntArray
    n_donors_by_label: dict[str, int]
    n_intra_by_label: dict[str, int]
    n_inter_by_label: dict[str, int]
    f_intra_by_label: dict[str, float]
    f_inter_by_label: dict[str, float]
    f_free_donors: float
    p_inf: float
    percolates_pbc: bool
    percolation_axes: tuple[bool, bool, bool]
    mean_inter_degree: float
    mean_bridge_multiplicity: float
    chi_susceptibility: float
    pair_counts: dict[tuple[int, int], int]
    percolation_dimension: int

    def to_polymer_network(self, min_bridges: int = 1) -> PolymerNetwork:
        """Build an undirected molecule-level :class:`PolymerNetwork` from intermolecular H-bonds.

        Nodes are the unique molecule IDs from ``self.molecule_ids``. An edge is
        added between molecules ``(u, v)`` whenever they share at least
        ``min_bridges`` intermolecular hydrogen bonds.
        """
        if min_bridges < 1:
            raise ValueError("min_bridges must be >= 1")
        edges = [pair for pair, count in self.pair_counts.items() if count >= min_bridges]
        graph = nx.Graph()
        graph.add_nodes_from(int(m) for m in self.molecule_ids)
        graph.add_edges_from(edges)
        return PolymerNetwork(graph, edges)

    def summary(self) -> dict[str, object]:
        """Return a JSON-serializable summary of frame metrics."""
        return {
            "n_molecules": self.n_molecules,
            "n_donors_by_label": dict(self.n_donors_by_label),
            "n_intra_by_label": dict(self.n_intra_by_label),
            "n_inter_by_label": dict(self.n_inter_by_label),
            "f_intra_by_label": {k: round(v, 6) for k, v in self.f_intra_by_label.items()},
            "f_inter_by_label": {k: round(v, 6) for k, v in self.f_inter_by_label.items()},
            "f_free_donors": round(self.f_free_donors, 6),
            "p_inf": round(self.p_inf, 6),
            "percolates_pbc": self.percolates_pbc,
            "percolation_axes": list(self.percolation_axes),
            "percolation_dimension": self.percolation_dimension,
            "mean_inter_degree": round(self.mean_inter_degree, 6),
            "mean_bridge_multiplicity": round(self.mean_bridge_multiplicity, 6),
            "chi_susceptibility": round(self.chi_susceptibility, 6),
            "n_inter_pairs": len(self.pair_counts),
        }


class HBondNetworkAnalysis:
    """Periodic hydrogen-bond network analyzer for one coordinate frame.

    Parameters
    ----------
    coordinates:
        Atomic positions of shape ``(n_atoms, 3)``.
    box_lengths:
        Orthorhombic periodic box lengths ``(Lx, Ly, Lz)`` in the same units as
        ``coordinates``.
    atom_molecule_ids:
        Integer molecule ID for each atom, shape ``(n_atoms,)``. Need not be
        contiguous or uniform in molecule size.
    sites:
        Donor ``(D, H)`` pairs grouped by label and acceptor atom indices.
    config:
        Distance and angle cutoffs (defaults: ``3.5`` and ``150.0`` degrees).
    bonds:
        Optional ``(n_bonds, 2)`` zero-based covalent bonds. When provided and
        ``unwrap=True`` (the default), molecules are made whole via
        :func:`unwrap_molecules` so BFS image-vector percolation cannot produce
        false wraps on chains split across periodic boundaries. When ``bonds``
        is omitted, ``coordinates`` are assumed to contain whole molecules.
    unwrap:
        Whether to unwrap molecules using ``bonds`` before analysis (default ``True``).
    """

    def __init__(
        self,
        coordinates: FloatArray,
        box_lengths: FloatArray,
        atom_molecule_ids: IntArray,
        sites: HBondSiteSpec,
        config: HBondConfig | None = None,
        bonds: IntArray | None = None,
        unwrap: bool = True,
    ) -> None:
        coords = np.array(coordinates, dtype=np.float64, copy=True)
        box = np.array(box_lengths, dtype=np.float64, copy=True)
        mol_ids = np.array(atom_molecule_ids, dtype=np.int64, copy=True)

        if coords.ndim != 2 or coords.shape[1] != 3 or not np.isfinite(coords).all():
            raise ValueError("coordinates must be a finite (n_atoms, 3) array")
        if box.shape != (3,) or not np.isfinite(box).all() or np.any(box <= 0.0):
            raise ValueError("box_lengths must be a finite, strictly positive (3,) array")
        if mol_ids.shape != (coords.shape[0],):
            raise ValueError("atom_molecule_ids must have shape (n_atoms,)")

        n_atoms = coords.shape[0]
        for label, pairs in sites.donors.items():
            if pairs.size and (pairs.min() < 0 or pairs.max() >= n_atoms):
                raise ValueError(f"donor group {label!r} contains atom index outside [0, {n_atoms})")
        if sites.acceptors.size and (sites.acceptors.min() < 0 or sites.acceptors.max() >= n_atoms):
            raise ValueError(f"acceptors contains atom index outside [0, {n_atoms})")

        if bonds is not None and unwrap:
            coords = unwrap_molecules(coords, bonds, box)

        self.coordinates = coords
        self.box_lengths = box
        self.atom_molecule_ids = mol_ids
        self.sites = sites
        self.config = config if config is not None else HBondConfig()

    @classmethod
    def from_repeated_molecules(
        cls,
        coordinates: FloatArray,
        box_lengths: FloatArray,
        n_molecules: int,
        atoms_per_molecule: int,
        local_donors: Mapping[str, Sequence[tuple[int, int]]],
        local_acceptors: Sequence[int],
        local_bonds: Sequence[tuple[int, int]] | None = None,
        config: HBondConfig | None = None,
    ) -> HBondNetworkAnalysis:
        """Convenience constructor for systems of ``n_molecules`` identical chains."""
        sites = HBondSiteSpec.from_repeated_molecule(
            n_molecules=n_molecules,
            atoms_per_molecule=atoms_per_molecule,
            local_donors=local_donors,
            local_acceptors=local_acceptors,
        )
        atom_mol_ids = np.repeat(np.arange(n_molecules, dtype=np.int64), atoms_per_molecule)
        bonds = None
        if local_bonds is not None and len(local_bonds) > 0:
            lb = np.asarray(local_bonds, dtype=np.int64)
            if lb.ndim != 2 or lb.shape[1] != 2:
                raise ValueError("local_bonds must have shape (n_local_bonds, 2)")
            offsets = np.arange(n_molecules, dtype=np.int64) * atoms_per_molecule
            bonds = (offsets[:, None, None] + lb[None, :, :]).reshape(-1, 2)
        return cls(
            coordinates=coordinates,
            box_lengths=box_lengths,
            atom_molecule_ids=atom_mol_ids,
            sites=sites,
            config=config,
            bonds=bonds,
            unwrap=bonds is not None,
        )

    def run(self) -> HBondResult:
        """Detect hydrogen bonds and compute network topology and PBC percolation invariants."""
        coords = self.coordinates
        box = self.box_lengths
        mol_ids = self.atom_molecule_ids
        r_cut = self.config.r_da_cut
        ang_min = self.config.angle_dha_min_deg

        unique_mols = np.unique(mol_ids)
        unique_mols.setflags(write=False)
        n_mols = int(unique_mols.size)

        acc_idx = self.sites.acceptors
        acc_coords = coords[acc_idx]
        acc_mols = mol_ids[acc_idx]

        n_donors_by_label: dict[str, int] = {}
        n_intra_by_label: dict[str, int] = {}
        n_inter_by_label: dict[str, int] = {}

        # Track unique bonded donor sites across all labels (in case a site appears in >1 label)
        all_donor_sites: set[tuple[int, int]] = set()
        bonded_donor_sites: set[tuple[int, int]] = set()

        # Molecule-level intermolecular multigraph with signed periodic image shifts:
        # An edge (u -> v, shift) means molecule u in image (0,0,0) bonds to molecule v in image `shift`.
        adj: dict[int, list[tuple[int, tuple[int, int, int]]]] = defaultdict(list)
        pair_counts: dict[tuple[int, int], int] = defaultdict(int)

        for label, donor_pairs in self.sites.donors.items():
            n_donors_by_label[label] = int(donor_pairs.shape[0])
            n_intra = 0
            n_inter = 0

            for d_arr, h_arr in donor_pairs:
                d_idx = int(d_arr)
                h_idx = int(h_arr)
                site_key = (d_idx, h_idx)
                all_donor_sites.add(site_key)

                if acc_idx.size == 0:
                    continue

                pd = coords[d_idx]
                ph = coords[h_idx]
                d_mol = int(mol_ids[d_idx])

                # Minimum-image vector D -> A:
                # delta_da = (pa - pd) - shift_da * L
                # So molecule acc_mol in image (-shift_da) interacts with d_mol in image (0, 0, 0).
                delta_da, shifts_da = _minimum_image_and_shift(acc_coords - pd, box)
                dist_da = np.linalg.norm(delta_da, axis=1)
                cand = np.where((dist_da <= r_cut) & (acc_idx != d_idx))[0]
                if cand.size == 0:
                    continue

                # Wrap H relative to covalently bonded D (handles both unwrapped and non-split pairs)
                v_dh, _ = _minimum_image_and_shift(ph - pd, box)
                ph_near = pd + v_dh
                v_hd = pd - ph_near
                norm_hd = float(np.linalg.norm(v_hd))
                if norm_hd < 1e-12:
                    continue

                donor_bonded = False
                for idx in cand:
                    pa_mic = pd + delta_da[idx]
                    v_ha = pa_mic - ph_near
                    norm_ha = float(np.linalg.norm(v_ha))
                    if norm_ha < 1e-12:
                        continue
                    cos_ang = float(np.dot(v_hd, v_ha) / (norm_hd * norm_ha))
                    ang_deg = float(np.degrees(np.arccos(np.clip(cos_ang, -1.0, 1.0))))
                    if ang_deg < ang_min:
                        continue

                    donor_bonded = True
                    a_mol = int(acc_mols[idx])
                    if a_mol == d_mol:
                        n_intra += 1
                    else:
                        n_inter += 1
                        sh = (
                            -int(shifts_da[idx, 0]),
                            -int(shifts_da[idx, 1]),
                            -int(shifts_da[idx, 2]),
                        )
                        adj[d_mol].append((a_mol, sh))
                        adj[a_mol].append((d_mol, (-sh[0], -sh[1], -sh[2])))
                        pair = (d_mol, a_mol) if d_mol < a_mol else (a_mol, d_mol)
                        pair_counts[pair] += 1

                if donor_bonded:
                    bonded_donor_sites.add(site_key)

            n_intra_by_label[label] = n_intra
            n_inter_by_label[label] = n_inter

        # Connected components & exact PBC wrapping check via BFS image coordinates
        visited: dict[int, tuple[int, int, int]] = {}
        comp_sizes: list[int] = []
        wrap_axes = [False, False, False]
        percolation_dimension = 0

        for start_arr in unique_mols:
            start = int(start_arr)
            if start in visited:
                continue
            queue: deque[tuple[int, tuple[int, int, int]]] = deque([(start, (0, 0, 0))])
            visited[start] = (0, 0, 0)
            size = 0
            periods: list[tuple[int, int, int]] = []
            while queue:
                u, img_u = queue.popleft()
                size += 1
                for v, sh in adj.get(u, ()):
                    img_v = (img_u[0] + sh[0], img_u[1] + sh[1], img_u[2] + sh[2])
                    if v not in visited:
                        visited[v] = img_v
                        queue.append((v, img_v))
                    elif visited[v] != img_v:
                        prev = visited[v]
                        for axis in range(3):
                            if img_v[axis] != prev[axis]:
                                wrap_axes[axis] = True
                        period = (img_v[0] - prev[0], img_v[1] - prev[1], img_v[2] - prev[2])
                        if _is_independent_period(periods, period):
                            periods.append(period)
            comp_sizes.append(size)
            percolation_dimension = max(percolation_dimension, len(periods))

        percolation_axes = (wrap_axes[0], wrap_axes[1], wrap_axes[2])
        percolates_pbc = any(percolation_axes)

        s_max = max(comp_sizes) if comp_sizes else 0
        p_inf = (s_max / n_mols) if n_mols > 0 else 0.0

        # Susceptibility chi = sum(s^2) / sum(s) over non-giant clusters
        removed_giant = False
        non_giant: list[int] = []
        for s in comp_sizes:
            if s == s_max and not removed_giant:
                removed_giant = True
                continue
            non_giant.append(s)
        non_giant_sum = sum(non_giant)
        chi = (sum(s * s for s in non_giant) / non_giant_sum) if non_giant_sum > 0 else 0.0

        # Unique neighbor degree & mean bridge multiplicity
        unique_neighbors: dict[int, set[int]] = defaultdict(set)
        for u, v in pair_counts:
            unique_neighbors[u].add(v)
            unique_neighbors[v].add(u)
        mean_deg = (
            sum(len(unique_neighbors[int(m)]) for m in unique_mols) / n_mols
            if n_mols > 0
            else 0.0
        )
        mean_mult = (sum(pair_counts.values()) / len(pair_counts)) if pair_counts else 0.0

        f_intra_by_label = {
            lbl: (n_intra_by_label[lbl] / n_donors_by_label[lbl]) if n_donors_by_label[lbl] > 0 else 0.0
            for lbl in n_donors_by_label
        }
        f_inter_by_label = {
            lbl: (n_inter_by_label[lbl] / n_donors_by_label[lbl]) if n_donors_by_label[lbl] > 0 else 0.0
            for lbl in n_donors_by_label
        }
        tot_unique_donors = len(all_donor_sites)
        f_free = (
            1.0 - (len(bonded_donor_sites) / tot_unique_donors)
            if tot_unique_donors > 0
            else 1.0
        )

        return HBondResult(
            n_molecules=n_mols,
            molecule_ids=unique_mols,
            n_donors_by_label=n_donors_by_label,
            n_intra_by_label=n_intra_by_label,
            n_inter_by_label=n_inter_by_label,
            f_intra_by_label=f_intra_by_label,
            f_inter_by_label=f_inter_by_label,
            f_free_donors=f_free,
            p_inf=p_inf,
            percolates_pbc=percolates_pbc,
            percolation_axes=percolation_axes,
            mean_inter_degree=mean_deg,
            mean_bridge_multiplicity=mean_mult,
            chi_susceptibility=chi,
            pair_counts=dict(pair_counts),
            percolation_dimension=percolation_dimension,
        )
