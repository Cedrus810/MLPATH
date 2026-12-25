"""Network line M1 (docs/DESIGN_LINE2_NETWORK_AND_KINETICS_2026-12-15.md §1): MIN / TS table
dedup, navigation tiers and mu_i, GRRM17 stop counter, save / load, three-center push-pull
candidates, signed perturbation, flat-ridge side remedy. CPU, no model."""

from types import SimpleNamespace

import numpy as np
import pytest
from ase import Atoms
from ase.build import molecule

from explore.afir_fragments import (
    perturbed_structure_pairs,
    ratios,
    three_center_pushpull,
)
from explore.afir_network import (
    RT_R_EV,
    MinTable,
    StopCounter,
    TsTable,
    components,
    load_network,
    save_network,
    select_next,
)
from explore.afir_window import widen_same_basin
from prrs.config import SearchConfig

CONFIG = SearchConfig(closed_shell_only=False)


def _water():
    return molecule("H2O")


def _rot(x, angle):
    c, s = np.cos(angle), np.sin(angle)
    r = np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])
    return (np.asarray(x) - np.mean(x, axis=0)) @ r.T + 5.0


# --- MIN table ---------------------------------------------------------------------------


def test_min_table_merges_rotated_permuted_and_mirrored_copies():
    w = _water()
    t = MinTable(w.numbers, CONFIG)
    a, new = t.add(w.positions, -10.0, "gen0")
    assert new and a.min_id == "M0000" and a.n_components == 1
    x = _rot(w.positions, 0.7)[[0, 2, 1]]  # rotated, the two H swapped
    b, new = t.add(x, -10.01, "path:1")
    assert not new and b is a and a.alias_sources == ["path:1"]
    m = w.positions * np.array([1.0, 1.0, -1.0])
    _, new = t.add(m, -10.0, "path:2")
    assert not new and len(t) == 1


def test_min_table_splits_on_energy_on_geometry_and_on_graph():
    w = _water()
    t = MinTable(w.numbers, CONFIG)
    t.add(w.positions, -10.0, "gen0")
    _, new = t.add(w.positions, -10.0 + 2 * CONFIG.basin_energy_eV, "e")
    assert new  # same structure, energy beyond basin_energy_eV
    bent = w.positions.copy()
    o = 0
    for h in (1, 2):  # open the angle: same graph, RMSD above the limit
        v = bent[h] - bent[o]
        bent[h] = bent[o] + 1.1 * np.linalg.norm(v) * np.array([np.sign(v[1]) or 1.0, 0.0, 0.0])
    node, new = t.add(bent, -10.0, "bent")
    assert new and node.identity == t.nodes[0].identity
    far = w.positions.copy()
    far[1] += np.array([0.0, 3.0, 0.0])  # one H gone: another graph
    node, new = t.add(far, -10.0, "split")
    assert new and node.identity != t.nodes[0].identity and node.n_components == 2


def test_components():
    assert components(4, [(0, 1), (2, 3)]) == 2
    assert components(3, [(0, 1), (1, 2)]) == 1


# --- TS table ----------------------------------------------------------------------------


def test_ts_table_dedup_counts_hits_and_upgrades_link():
    w = _water()
    t = TsTable(w.numbers, CONFIG)
    kw = dict(source_exp="M0001", source_layer="U2", source_label="a")
    a, new = t.add(w.positions, -9.0, min_sides=None, link_status="same_basin", **kw)
    assert new and a.ts_id == "T0000"
    frames = np.zeros((16, 3, 3))
    b, new = t.add(_rot(w.positions, 1.1), -9.0, min_sides=["M0001", "M0002"],
                   link_status="connected", window_frames=frames, **kw)  # fmt: skip
    assert not new and b is a and a.hits == 2
    assert a.link_status == "connected" and a.min_sides == ["M0001", "M0002"]
    assert np.asarray(a.window_frames).shape == (16, 3, 3)


# --- navigation --------------------------------------------------------------------------


def _table_with(rows):
    """rows: (identity, energy, n_components, selected, done)"""
    w = _water()
    t = MinTable(w.numbers, CONFIG)
    from explore.afir_network import MinNode

    for k, (ident, e, nc, sel, done) in enumerate(rows):
        t.nodes.append(MinNode(min_id=f"M{k:04d}", identity=ident, edges=[], n_components=nc,
                               energy_eV=e, positions=w.positions.tolist(), source="t",
                               selected_step=sel, expansion_done=done))  # fmt: skip
    return t


def test_species_tier_beats_lower_conformers_of_a_started_species():
    # P2 (expanded once, many low conformers) vs P4 (never expanded, higher)
    t = _table_with([
        ("R", 0.0, 2, 0, True),          # gen0 complex, done
        ("P2", -1.25, 1, 1, True),       # expanded
        ("P2", -1.24, 1, None, False),   # its other conformer
        ("P2", -1.20, 1, None, False),
        ("P4", -1.00, 1, None, False),
        ("P4", -0.90, 1, None, False),
        ("X", 2.5, 1, None, False),      # above ref + 2 eV
        ("C2", -0.5, 2, None, False),    # complex: not expanded by default
    ])  # fmt: skip
    xi = {n.min_id: 0.5 for n in t.nodes}
    r = select_next(t, seed=1, step=2, ref_energy_eV=0.0, xi=xi)
    assert r["tier"] == "species_round" and r["min_id"] == "M0004" and r["candidates"] == 1


def test_species_rotation_gives_each_species_a_second_conformer():
    # round 2: P2 and P4 both expanded once; P4 conformers are much lower but P2 still gets
    # its turn as soon as it has the fewest selected members
    t = _table_with([
        ("P4", -2.00, 1, 1, True),
        ("P4", -1.99, 1, None, False),
        ("P4", -1.98, 1, None, False),
        ("P2", -1.20, 1, 2, True),
        ("P2", -1.19, 1, None, False),
        ("S", -0.5, 1, 3, True),
        ("S", -0.4, 1, 4, True),      # side species already at 2
        ("S", -0.3, 1, None, False),
    ])  # fmt: skip
    xi = {n.min_id: 0.5 for n in t.nodes}
    r = select_next(t, seed=1, step=5, ref_energy_eV=0.0, xi=xi)
    assert r["tier"] == "species_round" and r["candidates"] == 2 and r["min_id"] == "M0001"
    t.get("M0001").selected_step, t.get("M0001").expansion_done = 5, True
    r = select_next(t, seed=1, step=6, ref_energy_eV=0.0, xi=xi)
    assert r["min_id"] == "M0004"  # P2's second conformer before P4's third


def test_connected_ts_makes_a_high_species_eligible():
    from explore.afir_network import TsNode

    t = _table_with([("R", 0.0, 2, -1, True), ("H", 3.0, 1, None, False)])
    assert select_next(t, seed=1, step=0, ref_energy_eV=0.0)["tier"] == "grrm17"
    ts = TsTable(t.numbers, CONFIG)
    ts.nodes.append(TsNode(ts_id="T0000", positions=[], energy_eV=3.5, min_sides=["M0000", "M0001"],
                           link_status="connected", source_exp="gen0", source_layer="wave",
                           source_label="x"))  # fmt: skip
    r = select_next(t, seed=1, step=0, ref_energy_eV=0.0, ts_table=ts)
    assert r["tier"] == "species_round" and r["min_id"] == "M0001"


def _access_case():
    t = _table_with([
        ("R", 0.0, 2, -1, True),
        ("P2", -1.25, 1, None, False),   # lowest P2 conformer, behind the high entry TS
        ("P2", -1.18, 1, None, False),   # behind the low entry TS
        ("P4", -1.90, 1, None, False),   # entry TS higher than P2's
        ("S", -3.00, 1, None, False),    # reached only from P4, over a lower second TS
        ("U", -4.00, 1, None, False),    # no TS route
        ("P2", -1.30, 1, None, False),   # no TS reaches this conformer
    ])  # fmt: skip
    ts = TsTable(_water().numbers, CONFIG)
    from explore.afir_network import TsNode

    for k, (e, sides, link) in enumerate([
        (0.67, ["M0000", "M0001"], "connected"), (0.43, ["M0002", "M0000"], "connected"),
        (0.52, ["M0000", "M0003"], "connected"), (0.10, ["M0003", "M0004"], "connected"),
        (0.01, ["M0000", "M0005"], "same_basin"),
    ]):  # fmt: skip
        ts.nodes.append(TsNode(f"T{k:04d}", [], e, sides, link, "g", "l", "x"))
    return t, ts


def test_access_energies_take_the_highest_ts_of_the_lowest_route():
    from explore.afir_network import access_energies

    sp, mb = access_energies(*_access_case(), {"R"})
    assert {k: sp[k] for k in ("P2", "P4", "S")} == {"P2": 0.43, "P4": 0.52, "S": 0.52}
    assert mb["M0001"] == 0.67 and mb["M0002"] == 0.43 and mb["M0004"] == 0.52
    assert "U" not in sp and "M0006" not in mb


def test_access_navigation_order_and_default_unchanged():
    t, ts = _access_case()
    kw = dict(seed=1, ref_energy_eV=0.0, ts_table=ts)
    order = []
    for step in range(6):
        r = select_next(t, step=step, nav="access", ref_identities={"R"}, **kw)
        assert r["tier"] == "species_access"
        n = t.get(r["min_id"])
        n.selected_step, n.expansion_done = step, True
        order.append(r["min_id"])
    # round 1 by access (P2; S and P4 share 0.52, the lower MIN first; U without a route
    # last), round 2 the next P2 conformers
    assert order == ["M0002", "M0004", "M0003", "M0005", "M0001", "M0006"]
    t, ts = _access_case()
    xi = {n.min_id: 0.5 for n in t.nodes}
    r = select_next(t, step=0, xi=xi, **kw)
    assert r["tier"] == "species_round" and r["min_id"] == "M0005"  # lowest MIN energy


def test_grrm17_tier_matches_hand_computation():
    t = _table_with([
        ("A", 0.0, 1, 0, True),
        ("A", 0.10, 1, None, False),
        ("A", 0.30, 1, None, False),
    ])
    xi = {"M0000": 0.9, "M0001": 0.3, "M0002": 0.8}
    r = select_next(t, seed=1, step=1, ref_energy_eV=-5.0, xi=xi)  # A above the cap
    m1 = 0.3 * np.exp(-0.10 / RT_R_EV)
    m2 = 0.8 * np.exp(-0.30 / RT_R_EV)
    assert r["tier"] == "grrm17" and r["min_id"] == ("M0002" if m2 > m1 else "M0001")
    assert r["dE_eV"] == pytest.approx(0.30 if m2 > m1 else 0.10)


def test_selection_is_reproducible_and_resumes_an_interrupted_expansion():
    rows = [("A", 0.0, 1, 0, True)] + [("A", 0.01 * k, 1, None, False) for k in range(1, 9)]
    t = _table_with(rows)
    a = select_next(t, seed=7, step=3, ref_energy_eV=0.0)
    b = select_next(t, seed=7, step=3, ref_energy_eV=0.0)
    assert a == b
    t.get(a["min_id"]).selected_step = 3  # selected, run interrupted before done
    r = select_next(t, seed=7, step=4, ref_energy_eV=0.0)
    assert r["tier"] == "resume" and r["min_id"] == a["min_id"]
    for n in t.nodes:
        n.expansion_done = True
    assert select_next(t, seed=7, step=5, ref_energy_eV=0.0) is None


# --- stop counter and persistence ---------------------------------------------------------


def test_stop_counter_resets_on_a_new_low_min_and_stops_after_p_paths():
    t = _table_with([("A", 0.0, 1, None, False), ("A", 0.5, 1, None, False)])
    s = StopCounter(3, n_low=1, p_limit=3)
    assert not s.observe(t)  # first observation sets the set
    assert not s.observe(t) and not s.observe(t)
    t.nodes[1].energy_eV = -1.0  # a new lowest MIN
    assert not s.observe(t) and s.since == 0
    assert [s.observe(t) for _ in range(3)] == [False, False, True]
    assert StopCounter(29).n_low == 87 and StopCounter(29).p_limit == 290


def test_save_load_round_trip(tmp_path):
    w = _water()
    mins, tss = MinTable(w.numbers, CONFIG), TsTable(w.numbers, CONFIG)
    mins.add(w.positions, -10.0, "gen0")
    tss.add(w.positions, -9.0, min_sides=None, link_status="same_basin", source_exp="M0000",
            source_layer="U1", source_label="x")  # fmt: skip
    stop = StopCounter(3, n_low=1, p_limit=2)
    stop.observe(mins)
    save_network(tmp_path, mins, tss, stop, step=4)
    m2, t2, s2, step = load_network(tmp_path, w.numbers, CONFIG)
    assert step == 4 and m2.to_dict() == mins.to_dict() and t2.to_dict() == tss.to_dict()
    assert s2.to_dict() == stop.to_dict()
    _, new = m2.add(_rot(w.positions, 0.3), -10.0, "again")  # dedup works after loading
    assert not new
    assert load_network(tmp_path / "none", w.numbers, CONFIG) is None


# --- three-center push-pull and signed perturbation --------------------------------------


def test_three_center_pushpull_rules_and_symmetry():
    a = molecule("CH3CHO")  # C-C(=O)H with a methyl
    from explore.afir_batch import edges_of

    bonded = {tuple(e) for e in edges_of(a.numbers, a.positions, CONFIG.bond_scale)}
    rr, _ = ratios(a.numbers, a.positions)
    items = three_center_pushpull(a, CONFIG)
    assert items
    for (i, j), (b, c) in items:
        assert i < j and (i, j) not in bonded and rr[i, j] <= 3.0
        assert b in (i, j) and c not in (i, j) and tuple(sorted((b, c))) in bonded
    z = a.numbers
    heavy = [1 not in (z[i], z[j], z[c]) for (i, j), (_, c) in items]
    assert heavy == sorted(heavy, reverse=True)  # heavy-only class first
    # one item per symmetry orbit: no two items are images under a graph automorphism
    from prrs.chemistry import automorphisms

    group, _ = automorphisms(a, CONFIG.bond_scale, CONFIG.active_atoms,
                             CONFIG.automorphism_limit)  # fmt: skip
    assert len(group) > 1  # the methyl H permutations

    def orbit(it):
        (i, j), (b, c) = it
        return {(tuple(sorted((int(g[i]), int(g[j])))), (int(g[b]), int(g[c]))) for g in group}

    orbits = [frozenset(orbit(it)) for it in items]
    assert len(set(orbits)) == len(items)
    # and every orbit of the full enumeration is represented
    n = len(a)
    full = set()
    for i in range(n):
        for j in range(i + 1, n):
            if rr[i, j] > 3.0 or (i, j) in bonded:
                continue
            for b in (i, j):
                for c in range(n):
                    if c not in (i, j) and tuple(sorted((b, c))) in bonded:
                        full.add(frozenset(orbit(((i, j), (b, c)))))
    assert full == set(orbits)


def test_signed_perturbation_pushes_one_pair_and_pulls_the_other():
    rng = np.random.default_rng(4)
    x = rng.normal(0.0, 1.6, (7, 3))
    z = np.full(7, 6)
    y = perturbed_structure_pairs(z, x, [(0, 4), (2, 5)], seed=3, signs=[+1, -1])
    d0 = np.linalg.norm(x[:, None] - x[None, :], axis=-1)
    d = np.linalg.norm(y[:, None] - y[None, :], axis=-1)
    assert d[0, 4] == pytest.approx(0.8 * d0[0, 4], rel=1e-3)
    assert d[2, 5] == pytest.approx(1.2 * d0[2, 5], rel=1e-3)
    same = perturbed_structure_pairs(z, x, [(0, 4), (2, 5)], seed=3)
    assert np.array_equal(same, perturbed_structure_pairs(z, x, [(0, 4), (2, 5)], seed=3,
                                                          signs=[+1, +1]))  # fmt: skip
    with pytest.raises(ValueError):
        perturbed_structure_pairs(z, x, [(0, 4)], signs=[+1, -1])


# --- flat-ridge side remedy ----------------------------------------------------------------


def _r(edges, ok=True):
    return SimpleNamespace(converged=ok, edges=[list(e) for e in edges])


def test_widen_same_basin_only_on_a_third_graph_and_replaces_when_split():
    start, end, plateau = {(0, 1)}, {(1, 2)}, {(0, 2)}
    graphs = [(frozenset(start), frozenset(end))]
    ci = {"ci_positions": np.zeros((3, 3))}
    tau = np.ones((3, 3))
    results = [
        (0, ci, tau, [_r(plateau), _r(plateau)]),  # same basin on a third graph: retried
        (0, ci, tau, [_r(start), _r(start)]),  # same basin = start graph: kept
        (0, ci, tau, [_r(start), _r(end)]),  # connected: kept
        (0, ci, tau, None),  # climb not converged
    ]
    calls = []

    def descend(starts):
        calls.append(len(starts))
        return [_r(start), _r(end)]

    out = widen_same_basin(results, graphs, descend, 0.20)
    assert calls == [2] and set(out) == {0}
    sides, used = out[0]
    assert used and {tuple(sides[0].edges[0]), tuple(sides[1].edges[0])} == {(0, 1), (1, 2)}
    # wide sides still the same graph -> not used
    out = widen_same_basin(results[:1], graphs, lambda s: [_r(plateau), _r(plateau)], 0.20)
    assert out[0][1] is False
    # the starts are x -/+ 0.20 tau_hat
    got = []
    widen_same_basin(results[:1], graphs, lambda s: got.extend(s) or [_r(start), _r(end)], 0.2)
    t = tau / np.linalg.norm(tau)
    assert np.allclose(got[0], -0.2 * t) and np.allclose(got[1], 0.2 * t)


def test_three_atom_pushpull_count_is_small():
    # H...H-H: one contact (0, 2), pull on the bond at 2 -> (2, 1); with symmetry 0 <-> 2
    # orbit dedup keeps one representative
    a = Atoms("H3", positions=[[0, 0, 0], [1.8, 0, 0], [2.54, 0, 0]])
    items = three_center_pushpull(a, CONFIG)
    assert items == [((0, 1), (1, 2))] or items == [((0, 2), (2, 1))]
