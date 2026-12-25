"""Multi-generation AFIR network: MIN table, TS table, navigation, stop rule (design
docs/DESIGN_LINE2_NETWORK_AND_KINETICS_2026-12-15.md §1.2-1.6; navigation and stop from
docs/PLAN_AFIR_NETWORK_2026-11-18.md §3.3-3.4). Pure Python + numpy + prrs.chemistry, no
model: the runner (benchmarks/afir_mc/run_afir_network.py) feeds it converged E/F minima and
located saddles.

MIN table (§1.2.1): a MIN = converged, perturbation-confirmed E/F minimum (the caller's
contract). Duplicate of an existing MIN when the chemical identity (prrs chemical_key) is
equal AND the symmetric RMSD (union of both structures' bond-graph automorphisms, mirror
image included) <= config.basin_rmsd_A AND |dE| <= config.basin_energy_eV; a duplicate only
adds its source to alias_sources. Same graph, RMSD above the limit = another conformer MIN.

TS table (§1.2.2): duplicate when symmetric RMSD <= basin_rmsd_A and |dE| <= basin_energy_eV
(hits += 1); a later hit with link "connected" replaces a non-connected record's sides.

Navigation (§1.3; species rotation 2026-12-16 -- the other window's proposal, user「然后 我们
继续往下干 趁热 全干了」-- after network round 1 expanded only a (2+1) conformer that cannot
rearrange while lower (4+1) conformers dominated mu_i), tiers:
  0. resume: a MIN selected before whose expansion is not done;
  1. species rotation: eligible species = bond-graph species (identity) with an unexpanded
     candidate and lowest member energy <= ref_energy + species_cap_eV, or reached by a
     connected TS (ts_table); among them the species with the fewest selected members; the
     lowest unexpanded member of each such species is a candidate (round 1 = one conformer
     per species, round 2 = a second one per species, ...);
     nav="access" (2026-12-22, opt-in; default "rotation" unchanged): same eligibility and
     rounds, but species and their representative are ordered by access_energies -- the
     lowest highest-TS energy on a connected-TS route from the reactant species -- instead
     of by MIN energy and xi. Reason: b09 rotation took the lowest (2+1) conformer (entry TS
     +0.67 eV, cannot rearrange) over the one behind the lowest entry TS (+0.43 eV, can);
  2. GRRM17 (no eligible species): every unexpanded MIN.
Candidates: not expanded, single component (n_components == 1) unless expand_complex.
Pick = argmax mu_i = xi_i exp(-dE_i / RT_R) / sum_j exp(-dE_j / RT_R) over the tier's
candidates, dE_i relative to the lowest MIN of the table, RT_R = k_B 2981.5 K = 0.257 eV,
xi_i uniform [0, 1) from numpy default_rng([seed, step]) in min_id order (reproducible).

Stop (§1.6, GRRM17): observe() after every path; the run stops when the last p_L = 10 N_T
paths did not change the set of the n_L = 3 N_T lowest MINs.
"""

from __future__ import annotations

import json
import os
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np

KB_EV = 8.617333262e-5
T_R_K = 2981.5
RT_R_EV = KB_EV * T_R_K  # 0.2569 eV
SPECIES_CAP_EV = 2.0


def components(n_atoms, edges):
    """Number of connected components of a bond graph (list of (i, j))."""
    parent = list(range(n_atoms))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for i, j in edges:
        parent[find(int(i))] = find(int(j))
    return len({find(a) for a in range(n_atoms)})


def _atoms(numbers, positions):
    from ase import Atoms

    return Atoms(numbers=np.asarray(numbers), positions=np.asarray(positions, float))


class _Symmetry:
    """Symmetric RMSD over the union of both structures' automorphism groups, mirror image
    included (as run_mc_afir_batch.peak_rmsd); groups cached per key."""

    def __init__(self, numbers, config):
        self.numbers = np.asarray(numbers)
        self.config = config
        self._groups = {}

    def group(self, key, positions):
        """Automorphism group of the structure's bond graph. Cached per bond graph (the group
        depends only on it): on b09 one enumeration takes 3.7 s (|Aut| = 1152), per-structure
        caching made the gen0 import take > 7 min (smoke 2026-12-15). ``key`` is unused."""
        from .afir_batch import edges_of

        c = self.config
        gkey = tuple(map(tuple, edges_of(self.numbers, positions, c.bond_scale)))
        if gkey not in self._groups:
            from prrs.chemistry import automorphisms

            g, _ = automorphisms(_atoms(self.numbers, positions), c.bond_scale,
                                 c.active_atoms, c.automorphism_limit)  # fmt: skip
            self._groups[gkey] = [np.asarray(p) for p in g] or [np.arange(len(self.numbers))]
        return self._groups[gkey]

    def rmsd(self, x, gx, y, gy):
        from prrs.chemistry import symmetric_rmsd

        a, b = _atoms(self.numbers, x), _atoms(self.numbers, y)
        perms = list(gx) + list(gy)
        best = float("inf")
        for sign in (1.0, -1.0):
            b.positions = sign * np.asarray(y, float)
            best = min(best, symmetric_rmsd(a, b, perms, self.config.active_atoms))
        return float(best)


def identity_of(numbers, positions, config):
    """Chemical identity as run_mc_afir.identity."""
    from prrs.chemistry import chemical_key

    return chemical_key(
        _atoms(numbers, positions),
        config.bond_scale,
        config.active_atoms,
        charge_sensitive=config.charge_sensitive,
        charge=config.total_charge,
        multiplicity=config.multiplicity,
        parity_tolerance=config.parity_tolerance,
    )["key"]


@dataclass
class MinNode:
    min_id: str
    identity: str
    edges: list
    n_components: int
    energy_eV: float
    positions: list
    source: str
    expanded_layers: list = field(default_factory=list)
    expansion_done: bool = False
    selected_step: int | None = None
    forwards_spent: int = 0
    alias_sources: list = field(default_factory=list)


@dataclass
class TsNode:
    ts_id: str
    positions: list
    energy_eV: float
    min_sides: list | None
    link_status: str
    source_exp: str
    source_layer: str
    source_label: str
    window_frames: list | None = None
    hits: int = 1


def _write(path, obj):
    path = Path(path)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(obj, indent=1) + "\n")
    os.replace(tmp, path)


class MinTable:
    def __init__(self, numbers, config, nodes=None):
        self.numbers = np.asarray(numbers)
        self.config = config
        self.nodes: list[MinNode] = list(nodes or [])
        self._sym = _Symmetry(numbers, config)

    def __len__(self):
        return len(self.nodes)

    def get(self, min_id):
        return next(n for n in self.nodes if n.min_id == min_id)

    def match(self, positions, energy_eV, identity, key="new"):
        """The existing MIN this structure duplicates (module doc), or None."""
        x = np.asarray(positions, float)
        c = self.config
        gx = None
        for n in self.nodes:
            if n.identity != identity or abs(n.energy_eV - energy_eV) > c.basin_energy_eV:
                continue
            if gx is None:
                gx = self._sym.group(("new", key, x.tobytes()), x)
            gy = self._sym.group(n.min_id, n.positions)
            if self._sym.rmsd(x, gx, n.positions, gy) <= c.basin_rmsd_A:
                return n
        return None

    def add(self, positions, energy_eV, source, *, identity=None, edges=None, dedup=True):
        """Insert a confirmed minimum; returns (node, new). ``dedup=False``: the caller
        knows it is distinct (e.g. the runner's already merged reactant-complex nodes)."""
        from .afir_batch import edges_of

        x = np.asarray(positions, float)
        c = self.config
        if edges is None:
            edges = edges_of(self.numbers, x, c.bond_scale)
        edges = sorted([int(i), int(j)] for i, j in edges)
        if identity is None:
            identity = identity_of(self.numbers, x, c)
        if dedup:
            n = self.match(x, energy_eV, identity, key=source)
            if n is not None:
                n.alias_sources.append(source)
                return n, False
        node = MinNode(
            min_id=f"M{len(self.nodes):04d}", identity=identity, edges=edges,
            n_components=components(len(self.numbers), edges), energy_eV=float(energy_eV),
            positions=x.tolist(), source=source,
        )  # fmt: skip
        self.nodes.append(node)
        return node, True

    def lowest_ids(self, n):
        order = sorted(self.nodes, key=lambda q: (q.energy_eV, q.min_id))
        return tuple(sorted(q.min_id for q in order[:n]))

    def to_dict(self):
        return {"mins": [asdict(n) for n in self.nodes]}

    @classmethod
    def from_dict(cls, numbers, config, d):
        return cls(numbers, config, [MinNode(**r) for r in d["mins"]])


class TsTable:
    def __init__(self, numbers, config, nodes=None):
        self.numbers = np.asarray(numbers)
        self.config = config
        self.nodes: list[TsNode] = list(nodes or [])
        self._sym = _Symmetry(numbers, config)

    def __len__(self):
        return len(self.nodes)

    def add(self, positions, energy_eV, *, min_sides, link_status, source_exp, source_layer,
            source_label, window_frames=None):  # fmt: skip
        """Insert a located saddle; returns (node, new)."""
        x = np.asarray(positions, float)
        c = self.config
        frames = None if window_frames is None else np.asarray(window_frames, float).tolist()
        gx = None
        for n in self.nodes:
            if abs(n.energy_eV - energy_eV) > c.basin_energy_eV:
                continue
            if gx is None:
                gx = self._sym.group(("new", source_label, x.tobytes()), x)
            gy = self._sym.group(n.ts_id, n.positions)
            if self._sym.rmsd(x, gx, n.positions, gy) <= c.basin_rmsd_A:
                n.hits += 1
                if link_status == "connected" and n.link_status != "connected":
                    n.min_sides, n.link_status = min_sides, link_status
                    if frames is not None:
                        n.window_frames = frames
                return n, False
        node = TsNode(
            ts_id=f"T{len(self.nodes):04d}", positions=x.tolist(), energy_eV=float(energy_eV),
            min_sides=min_sides, link_status=link_status, source_exp=source_exp,
            source_layer=source_layer, source_label=source_label, window_frames=frames,
        )  # fmt: skip
        self.nodes.append(node)
        return node, True

    def to_dict(self):
        return {"ts": [asdict(n) for n in self.nodes]}

    @classmethod
    def from_dict(cls, numbers, config, d):
        return cls(numbers, config, [TsNode(**r) for r in d["ts"]])


def access_energies(table, ts_table, ref_identities):
    """(species, member) access energies, eV: {identity: e} and {min_id: e}. A species' value
    is the minimum over connected-TS routes from the reactant species (``ref_identities``) of
    the highest TS energy on the route (conformers of one species count as connected); a
    member's value is the lowest TS that reaches that MIN itself from an accessible species.
    Absent = no connected route."""
    ident = {n.min_id: n.identity for n in table.nodes}
    links = [(t.energy_eV, *t.min_sides) for t in ts_table.nodes
             if t.link_status == "connected" and t.min_sides
             and all(m in ident for m in t.min_sides)]  # fmt: skip
    species = {i: -float("inf") for i in ref_identities}
    member = {}
    changed = True
    while changed:
        changed = False
        for e, a, b in links:
            for p, q in ((a, b), (b, a)):
                if ident[p] == ident[q] or ident[p] not in species:
                    continue
                v = max(species[ident[p]], e)
                if v < member.get(q, float("inf")):
                    member[q], changed = v, True
                if v < species.get(ident[q], float("inf")):
                    species[ident[q]], changed = v, True
    return species, member


def _candidates(table, expand_complex):
    return [n for n in table.nodes
            if not n.expansion_done and (expand_complex or n.n_components == 1)]  # fmt: skip


def select_next(table, *, seed, step, ref_energy_eV, species_cap_eV=SPECIES_CAP_EV,
                rt_eV=RT_R_EV, expand_complex=False, xi=None, ts_table=None, nav="rotation",
                ref_identities=()):  # fmt: skip
    """Next MIN to expand (module doc). Returns a record dict (min_id, tier, dE, xi, mu,
    candidates) or None when nothing is left. ``xi``: {min_id: value}, tests only.
    ``ts_table``: species reached by one of its connected TSs are eligible for the species
    rotation whatever their energy. ``nav="access"`` (module doc) needs ``ts_table`` and
    ``ref_identities``, the reactant species."""
    if nav not in ("rotation", "access"):
        raise ValueError(f"nav: rotation / access, got {nav!r}")
    if not table.nodes:
        return None
    for n in table.nodes:
        if n.selected_step is not None and not n.expansion_done:
            return {"min_id": n.min_id, "tier": "resume", "step": step}
    cands = _candidates(table, expand_complex)
    if not cands:
        return None
    by_id = {n.min_id: n for n in table.nodes}
    reached = set()
    for t in (ts_table.nodes if ts_table is not None else []):
        if t.link_status == "connected" and t.min_sides:
            reached |= {by_id[m].identity for m in t.min_sides if m in by_id}
    low, count = {}, {}
    for n in table.nodes:
        low[n.identity] = min(low.get(n.identity, n.energy_eV), n.energy_eV)
        count[n.identity] = count.get(n.identity, 0) + (n.selected_step is not None)
    inf = float("inf")
    sp_acc, mb_acc = access_energies(table, ts_table, ref_identities) \
        if nav == "access" and ts_table is not None else ({}, {})  # fmt: skip

    def rep_key(n):
        return (mb_acc.get(n.min_id, inf), n.energy_eV, n.min_id)

    best = {}
    for n in cands:
        if low[n.identity] > ref_energy_eV + species_cap_eV and n.identity not in reached:
            continue
        b = best.get(n.identity)
        if b is None or (rep_key(n) < rep_key(b) if nav == "access"
                         else n.energy_eV < b.energy_eV):  # fmt: skip
            best[n.identity] = n
    if best:
        fewest = min(count[i] for i in best)
        tier = "species_round"
        pool = [n for i, n in best.items() if count[i] == fewest]
        if nav == "access":
            n = min(pool, key=lambda q: (sp_acc.get(q.identity, inf), *rep_key(q)))
            acc = [d.get(k) for d, k in ((sp_acc, n.identity), (mb_acc, n.min_id))]
            return {
                "min_id": n.min_id, "tier": "species_access", "step": int(step),
                "access_species_eV": None if acc[0] is None else acc[0] - ref_energy_eV,
                "access_member_eV": None if acc[1] is None else acc[1] - ref_energy_eV,
                "candidates": len(pool),
            }  # fmt: skip
    else:
        tier, pool = "grrm17", cands
    pool = sorted(pool, key=lambda q: q.min_id)
    e0 = min(n.energy_eV for n in table.nodes)
    de = np.array([n.energy_eV - e0 for n in pool])
    if xi is None:
        rng = np.random.default_rng([int(seed), int(step)])
        xs = rng.random(len(pool))
    else:
        xs = np.array([xi[n.min_id] for n in pool])
    w = np.exp(-(de - de.min()) / rt_eV)
    mu = xs * w / w.sum()
    k = int(np.argmax(mu))
    return {
        "min_id": pool[k].min_id, "tier": tier, "step": int(step),
        "dE_eV": float(de[k]), "xi": float(xs[k]), "mu": float(mu[k]),
        "candidates": len(pool),
    }  # fmt: skip


class StopCounter:
    """GRRM17 stop: the last p_limit paths did not change the n_low lowest MINs."""

    def __init__(self, n_atoms, *, n_low=None, p_limit=None, low=None, since=0):
        self.n_low = int(n_low if n_low is not None else 3 * n_atoms)
        self.p_limit = int(p_limit if p_limit is not None else 10 * n_atoms)
        self.low = tuple(low) if low is not None else None
        self.since = int(since)

    def observe(self, table):
        """Call once per finished path, after its MINs went into ``table``. True = stop."""
        low = table.lowest_ids(self.n_low)
        if low != self.low:
            self.low, self.since = low, 0
        else:
            self.since += 1
        return self.since >= self.p_limit

    def to_dict(self):
        return {"n_low": self.n_low, "p_limit": self.p_limit,
                "low": list(self.low) if self.low is not None else None,
                "since": self.since}  # fmt: skip


def save_network(out, mins, tss, stop, step):
    """min_table.json (MINs + stop state + navigation step) and ts_table.json, atomically."""
    out = Path(out)
    _write(out / "min_table.json", {**mins.to_dict(), "stop": stop.to_dict(), "step": step})
    _write(out / "ts_table.json", tss.to_dict())


def load_network(out, numbers, config):
    """(mins, tss, stop, step) from save_network's files; None when absent."""
    out = Path(out)
    if not (out / "min_table.json").exists():
        return None
    d = json.loads((out / "min_table.json").read_text())
    t = json.loads((out / "ts_table.json").read_text()) if (out / "ts_table.json").exists() \
        else {"ts": []}  # fmt: skip
    mins = MinTable.from_dict(numbers, config, d)
    tss = TsTable.from_dict(numbers, config, t)
    stop = StopCounter(len(numbers), **d["stop"])
    return mins, tss, stop, int(d["step"])
