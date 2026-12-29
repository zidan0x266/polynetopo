"""Tests for periodic hydrogen-bond network topology and PBC percolation (graph_analysis.hbond)."""

from __future__ import annotations

import json

import igraph  # noqa: F401  (must precede numpy/networkx per package convention)
import numpy as np
import pytest

from graph_analysis import NetworkAnalysisPipeline, PolymerNetwork
from graph_analysis.hbond import (
    HBondConfig,
    HBondNetworkAnalysis,
    HBondSiteSpec,
    _is_independent_period,
    unwrap_molecules,
)


def test_unwrap_molecules_reconstructs_pbc_split_chains() -> None:
    """Chains split across multiple periodic faces are reconstructed whole without altering bond lengths."""
    box = np.array([10.0, 10.0, 10.0])
    # Molecule 0 (3 atoms): (0.5, 0.5, 0.5) -- (9.5, 0.5, 0.5) -- (8.5, 9.5, 0.5)
    # Molecule 1 (2 atoms): (4.0, 4.0, 9.5) -- (4.0, 4.0, 0.5)
    coords = np.array(
        [
            [0.5, 0.5, 0.5],
            [9.5, 0.5, 0.5],
            [8.5, 9.5, 0.5],
            [4.0, 4.0, 9.5],
            [4.0, 4.0, 0.5],
        ]
    )
    bonds = np.array([[0, 1], [1, 2], [3, 4]])

    whole = unwrap_molecules(coords, bonds, box)
    assert np.allclose(whole[0], [0.5, 0.5, 0.5])
    assert np.allclose(whole[1], [-0.5, 0.5, 0.5])
    assert np.allclose(whole[2], [-1.5, -0.5, 0.5])
    assert np.allclose(whole[3], [4.0, 4.0, 9.5])
    assert np.allclose(whole[4], [4.0, 4.0, 10.5])

    # Every bond length in unwrapped coordinates matches its true short length
    for u, v in bonds:
        assert np.linalg.norm(whole[v] - whole[u]) < 2.0


def test_intra_vs_inter_labels_and_geometric_cutoffs() -> None:
    """Separates intramolecular vs intermolecular H-bonds by donor label and enforces cutoffs."""
    box = np.array([30.0, 30.0, 30.0])
    # Molecule 0 (atoms 0..4):
    #   0=N, 1=H_N (pointing +x toward mol 1 acceptor 5),
    #   2=O_OH, 3=H_OH (pointing +y toward own acceptor 4 -> intramolecular loop),
    #   4=O_carbonyl
    # Molecule 1 (atoms 5..7):
    #   5=O_carbonyl (accepts from mol 0 N-H),
    #   6=N, 7=H_N (bent at 120 deg to acceptor 4 -> rejected by 150 deg cutoff)
    coords = np.array(
        [
            [5.0, 5.0, 5.0],   # 0: N (mol 0)
            [6.0, 5.0, 5.0],   # 1: H_N (mol 0) -> 180 deg to atom 5 at x=8.0 (d_DA = 3.0)
            [5.0, 7.0, 5.0],   # 2: O_OH (mol 0)
            [5.0, 8.0, 5.0],   # 3: H_OH (mol 0) -> 180 deg to atom 4 at y=9.8 (d_DA = 2.8)
            [5.0, 9.8, 5.0],   # 4: O=C (mol 0)
            [8.0, 5.0, 5.0],   # 5: O=C (mol 1)
            [7.5, 9.8, 5.0],   # 6: N (mol 1) -> d_DA to atom 4 = 2.5 <= 3.5
            [7.5, 10.8, 5.0],  # 7: H_N (mol 1) -> angle(6-7...4) < 90 deg -> rejected
        ]
    )
    mol_ids = np.array([0, 0, 0, 0, 0, 1, 1, 1])
    sites = HBondSiteSpec(
        donors={"NH": np.array([[0, 1], [6, 7]]), "OH": np.array([[2, 3]])},
        acceptors=np.array([4, 5]),
    )

    res = HBondNetworkAnalysis(coords, box, mol_ids, sites, HBondConfig(3.5, 150.0)).run()
    assert res.n_molecules == 2
    assert res.n_intra_by_label == {"NH": 0, "OH": 1}
    assert res.n_inter_by_label == {"NH": 1, "OH": 0}
    assert res.f_intra_by_label == {"NH": 0.0, "OH": 1.0}
    assert res.f_inter_by_label == {"NH": 0.5, "OH": 0.0}
    assert np.isclose(res.f_free_donors, 1.0 / 3.0)
    assert res.p_inf == 1.0
    assert not res.percolates_pbc
    assert res.percolation_axes == (False, False, False)
    assert res.percolation_dimension == 0
    assert res.mean_inter_degree == 1.0
    assert res.mean_bridge_multiplicity == 1.0
    assert res.chi_susceptibility == 0.0

    # Tightening r_da_cut to 2.9 drops the intermolecular N-H...O (d=3.0) while keeping intra O-H (d=2.8)
    tight = HBondNetworkAnalysis(coords, box, mol_ids, sites, HBondConfig(2.9, 150.0)).run()
    assert tight.n_inter_by_label["NH"] == 0
    assert tight.n_intra_by_label["OH"] == 1
    assert tight.p_inf == 0.5
    assert tight.chi_susceptibility == 1.0


def test_pbc_split_dimer_does_not_falsely_percolate_when_unwrapped() -> None:
    """Regression test: a 2-molecule dimer with 2 parallel H-bonds split across PBC must NOT percolate."""
    box = np.array([10.0, 10.0, 10.0])
    # Molecule 0: D1(1.5) -- spacer C(0.5) -- D2(9.5, wrapped across x=0; unwrapped = -0.5)
    # Molecule 1 (whole): A1(1.5, 3.4) -- A2(0.1, 3.4)
    # Each donor forms exactly one H-bond (D1->A1 at 180 deg; D2->A2 at 162.5 deg; cross-pairs < 144 deg).
    # Without unwrapping, D1->A1 has shift_x=0 while D2(9.5)->A2(0.1) has shift_x=-1 (spurious wrap!).
    coords = np.array(
        [
            [1.5, 0.5, 5.0],   # 0: D1 (mol 0)
            [1.5, 1.5, 5.0],   # 1: H1 (mol 0)
            [0.5, 0.5, 5.0],   # 2: C spacer (mol 0)
            [9.5, 0.5, 5.0],   # 3: D2 (mol 0, wrapped across x=0 from C; true dist=1.0)
            [9.5, 1.5, 5.0],   # 4: H2 (mol 0)
            [1.5, 3.4, 5.0],   # 5: A1 (mol 1)
            [0.1, 3.4, 5.0],   # 6: A2 (mol 1, bonded to A1, whole)
        ]
    )
    bonds = np.array([[0, 1], [0, 2], [2, 3], [3, 4], [5, 6]])
    mol_ids = np.array([0, 0, 0, 0, 0, 1, 1])
    sites = HBondSiteSpec(
        donors={"NH": np.array([[0, 1], [3, 4]])},
        acceptors=np.array([5, 6]),
    )

    # Without unwrapping (bonds=None), the split molecule triggers a spurious x-axis wrap:
    broken = HBondNetworkAnalysis(coords, box, mol_ids, sites).run()
    assert broken.percolates_pbc is True

    # With bonds supplied (unwrap=True), molecule 0 is made whole and the dimer does NOT percolate:
    fixed = HBondNetworkAnalysis(coords, box, mol_ids, sites, bonds=bonds).run()
    assert fixed.n_inter_by_label["NH"] == 2
    assert fixed.mean_bridge_multiplicity == 2.0
    assert fixed.percolates_pbc is False
    assert fixed.percolation_axes == (False, False, False)
    assert fixed.percolation_dimension == 0


def test_1d_and_2d_periodic_percolation_axes() -> None:
    """Detects exact periodic wrapping axes for a 1D chain (x) and a 2D periodic sheet (x, y)."""
    # 3 molecules spaced by 3.0 A along x in a 9.0 A box -> wraps along x only
    box_1d = np.array([9.0, 20.0, 20.0])
    coords_1d = []
    for k in range(3):
        x = 1.0 + 3.0 * k
        # atom 0 = D (x, 5, 5), atom 1 = H (x+1, 5, 5), atom 2 = A (x, 5, 5)
        # Keep D and A distinct (shift A slightly to x-0.1, D at x+0.1):
        coords_1d.extend([[x + 0.1, 5.0, 5.0], [x + 1.1, 5.0, 5.0], [x - 0.1, 5.0, 5.0]])
    coords_1d_arr = np.array(coords_1d)
    res_1d = HBondNetworkAnalysis.from_repeated_molecules(
        coordinates=coords_1d_arr,
        box_lengths=box_1d,
        n_molecules=3,
        atoms_per_molecule=3,
        local_donors={"NH": [(0, 1)]},
        local_acceptors=[2],
        local_bonds=[(0, 1), (0, 2)],
    ).run()
    assert res_1d.percolates_pbc is True
    assert res_1d.percolation_axes == (True, False, False)
    assert res_1d.percolation_dimension == 1
    assert res_1d.p_inf == 1.0
    assert res_1d.mean_inter_degree == 2.0

    # 3x3 grid spaced by 3.0 A in x and y (box 9x9x20) -> wraps along x and y, not z
    box_2d = np.array([9.0, 9.0, 20.0])
    coords_2d = []
    for ix in range(3):
        for iy in range(3):
            x, y = 1.0 + 3.0 * ix, 1.0 + 3.0 * iy
            # 0=Dx, 1=Hx (+x), 2=Dy, 3=Hy (+y), 4=A
            coords_2d.extend(
                [
                    [x + 0.1, y, 5.0],
                    [x + 1.1, y, 5.0],
                    [x, y + 0.1, 5.0],
                    [x, y + 1.1, 5.0],
                    [x - 0.1, y - 0.1, 5.0],
                ]
            )
    res_2d = HBondNetworkAnalysis.from_repeated_molecules(
        coordinates=np.array(coords_2d),
        box_lengths=box_2d,
        n_molecules=9,
        atoms_per_molecule=5,
        local_donors={"NH": [(0, 1), (2, 3)]},
        local_acceptors=[4],
        local_bonds=[(0, 1), (0, 4), (2, 3), (2, 4)],
    ).run()
    assert res_2d.percolates_pbc is True
    assert res_2d.percolation_axes == (True, True, False)
    assert res_2d.percolation_dimension == 2
    assert res_2d.p_inf == 1.0
    assert res_2d.mean_inter_degree == 4.0


X, Y, Z = (1, 0, 0), (0, 1, 0), (0, 0, 1)


def _directional_system(
    molecules: list[tuple[tuple[float, float, float], list[tuple[int, int, int]]]],
) -> tuple[np.ndarray, np.ndarray, HBondSiteSpec, np.ndarray]:
    """Build molecules that each donate one H-bond along every listed direction.

    A molecule at ``p`` has a D-H pair per direction and one acceptor just behind ``p``.
    Returns ``(coordinates, molecule_ids, sites, bonds)``.
    """
    coords: list[np.ndarray] = []
    mol_ids: list[int] = []
    donors: list[tuple[int, int]] = []
    acceptors: list[int] = []
    bonds: list[tuple[int, int]] = []
    for mol, (position, directions) in enumerate(molecules):
        p = np.array(position, dtype=float)
        first = len(coords)
        acceptor = first + 2 * len(directions)
        for k, direction in enumerate(directions):
            u = np.array(direction, dtype=float)
            u /= np.linalg.norm(u)
            d = first + 2 * k
            coords.extend([p + 0.1 * u, p + 1.1 * u])
            donors.append((d, d + 1))
            bonds.extend([(d, d + 1), (d, acceptor)])
        back = np.sum(np.array(directions, dtype=float), axis=0)
        coords.append(p - 0.1 * back / np.linalg.norm(back))
        acceptors.append(acceptor)
        mol_ids.extend([mol] * (2 * len(directions) + 1))
    sites = HBondSiteSpec(donors={"NH": np.array(donors)}, acceptors=np.array(acceptors))
    return np.array(coords), np.array(mol_ids), sites, np.array(bonds)


# name -> (molecules, cubic box length, percolation_axes, percolation_dimension)
PERCOLATION_CASES = {
    "isolated": ([((5.0, 5.0, 5.0), [X])], 10.0, (False, False, False), 0),
    "finite chain": (
        [((1.0 + 3.0 * k, 5.0, 5.0), [X]) for k in range(3)],
        20.0,
        (False, False, False),
        0,
    ),
    "chain along x": (
        [((1.0 + 3.0 * k, 5.0, 5.0), [X]) for k in range(3)],
        9.0,
        (True, False, False),
        1,
    ),
    "diagonal chain": (
        [((1.0 + 2.0 * k,) * 3, [(1, 1, 1)]) for k in range(3)],
        6.0,
        (True, True, True),
        1,
    ),
    "three unconnected chains": (
        [((1.0 + 3.0 * k, 1.0, 1.0), [X]) for k in range(3)]
        + [((5.0, 1.0 + 3.0 * k, 4.0), [Y]) for k in range(3)]
        + [((2.0, 6.0, 1.0 + 3.0 * k), [Z]) for k in range(3)],
        9.0,
        (True, True, True),
        1,
    ),
    "3D grid": (
        [
            ((1.0 + 3.0 * i, 1.0 + 3.0 * j, 1.0 + 3.0 * k), [X, Y, Z])
            for i in range(3)
            for j in range(3)
            for k in range(3)
        ],
        9.0,
        (True, True, True),
        3,
    ),
}


@pytest.mark.parametrize("case", PERCOLATION_CASES)
def test_percolation_dimension(case: str) -> None:
    """Counts independent periods within one cluster, unlike the per-axis wrap flags."""
    molecules, length, axes, dimension = PERCOLATION_CASES[case]
    coords, mol_ids, sites, bonds = _directional_system(molecules)
    res = HBondNetworkAnalysis(coords, np.full(3, length), mol_ids, sites, bonds=bonds).run()

    assert res.percolation_axes == axes
    assert res.percolation_dimension == dimension
    assert res.percolates_pbc == (res.percolation_dimension >= 1)
    summary = json.loads(json.dumps(res.summary()))
    assert summary["percolation_dimension"] == dimension


@pytest.mark.parametrize("case", PERCOLATION_CASES)
def test_percolation_dimension_ignores_labels_and_origin(case: str) -> None:
    """Permuting molecule IDs and translating the wrapped system leaves the result unchanged."""
    molecules, length, axes, dimension = PERCOLATION_CASES[case]
    coords, mol_ids, sites, bonds = _directional_system(molecules)
    rng = np.random.default_rng(0)
    for _ in range(10):
        new_ids = rng.permutation(len(molecules))
        shifted = np.mod(coords + rng.uniform(0.0, length, size=3), length)
        res = HBondNetworkAnalysis(
            shifted, np.full(3, length), new_ids[mol_ids], sites, bonds=bonds
        ).run()
        assert res.percolation_dimension == dimension
        assert res.percolation_axes == axes
        assert res.percolates_pbc == (dimension >= 1)


def test_independent_periods_match_matrix_rank() -> None:
    """The incremental integer basis has the same size as the rank of all periods."""
    rng = np.random.default_rng(0)
    for _ in range(500):
        vectors = rng.integers(-2, 3, size=(int(rng.integers(1, 7)), 3))
        basis: list[tuple[int, int, int]] = []
        for x, y, z in vectors.tolist():
            if _is_independent_period(basis, (x, y, z)):
                basis.append((x, y, z))
        assert len(basis) == np.linalg.matrix_rank(vectors)


def test_polydisperse_molecules_and_polymer_network_bridge() -> None:
    """Supports variable-size molecules with non-contiguous IDs and bridges to PolymerNetwork."""
    box = np.array([30.0, 30.0, 30.0])
    # 4 molecules with IDs [10, 20, 30, 40] forming a 3-cycle (10-20-30-10) + dangling 40 attached to 10
    # Put 10 at (10,10), 20 at (13,10), 30 at (11.5,12.5), 40 at (7,10)
    # Build explicit D->H->A pairs for edges (10->20), (20->30), (30->10), (40->10):
    def pair_toward(p_from: list[float], p_to: list[float]) -> tuple[list[float], list[float]]:
        a, b = np.array(p_from, float), np.array(p_to, float)
        u = (b - a) / np.linalg.norm(b - a)
        return a.tolist(), (a + 1.0 * u).tolist()

    a10, a20, a30, a40 = [10.0, 10.0, 10.0], [13.0, 10.0, 10.0], [11.5, 12.6, 10.0], [7.0, 10.0, 10.0]
    d10, h10 = pair_toward([10.2, 10.0, 10.0], a20)
    d20, h20 = pair_toward([12.9, 10.2, 10.0], a30)
    d30, h30 = pair_toward([11.4, 12.4, 10.0], a10)
    d40, h40 = pair_toward([7.2, 10.0, 10.0], a10)

    coords = np.array([a10, d10, h10, a20, d20, h20, a30, d30, h30, a40, d40, h40])
    mol_ids = np.array([10, 10, 10, 20, 20, 20, 30, 30, 30, 40, 40, 40])
    sites = HBondSiteSpec(
        donors={"all": np.array([[1, 2], [4, 5], [7, 8], [10, 11]])},
        acceptors=np.array([0, 3, 6, 9]),
    )

    res = HBondNetworkAnalysis(coords, box, mol_ids, sites).run()
    assert res.n_molecules == 4
    assert res.p_inf == 1.0
    assert not res.percolates_pbc

    net = res.to_polymer_network()
    assert isinstance(net, PolymerNetwork)
    assert set(net.graph.nodes()) == {10, 20, 30, 40}
    assert net.graph.number_of_edges() == 4

    # Feed directly into PolyNetopo's existing NetworkAnalysisPipeline (loops, danglings, Scanlan-Case)
    pipe_res = NetworkAnalysisPipeline(net).run()
    assert len(pipe_res.raw.loops) == 1
    assert len(pipe_res.raw.danglings) == 1
    assert set(pipe_res.raw.loops[0]) == {10, 20, 30}

    # min_bridges=2 filters out single-H-bond edges
    strict_net = res.to_polymer_network(min_bridges=2)
    assert strict_net.graph.number_of_edges() == 0

    summary = res.summary()
    assert summary["n_molecules"] == 4
    assert summary["n_inter_pairs"] == 4


def test_validation_errors() -> None:
    """Rejects invalid cutoffs, boxes, and out-of-range site indices."""
    with pytest.raises(ValueError, match="r_da_cut"):
        HBondConfig(r_da_cut=0.0)
    with pytest.raises(ValueError, match="angle_dha_min_deg"):
        HBondConfig(angle_dha_min_deg=200.0)

    coords = np.zeros((3, 3))
    mol_ids = np.array([0, 0, 0])
    sites = HBondSiteSpec(donors={"NH": np.array([[0, 5]])}, acceptors=np.array([2]))
    with pytest.raises(ValueError, match="outside"):
        HBondNetworkAnalysis(coords, np.array([10.0, 10.0, 10.0]), mol_ids, sites)
    with pytest.raises(ValueError, match="strictly positive"):
        HBondNetworkAnalysis(
            coords,
            np.array([10.0, 0.0, 10.0]),
            mol_ids,
            HBondSiteSpec(donors={}, acceptors=np.array([])),
        )
