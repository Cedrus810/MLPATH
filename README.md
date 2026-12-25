# MLPATH

[![License: AGPL v3](https://img.shields.io/badge/License-AGPL_v3-blue.svg)](https://www.gnu.org/licenses/agpl-3.0)
![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue)

English | [简体中文](README.zh-CN.md)

**Give it the reactants. It looks for the reactions.**

MLPATH searches for transition states and reaction networks on a machine-learning
interatomic potential (MLP). It starts from reactant structures only: no product, no
reaction coordinate, no transition-state guess. The search uses energies and forces;
the Hessian is computed only afterwards, to check what was found.

> **Status: research code.** It works on the systems we developed it on. On six held-out
> molecules it found none of the registered transition states. Read
> [What does not work yet](#what-does-not-work-yet) before relying on it.

## How it works

```
reactants
   │  place the molecules in many relative orientations and conformations
   ▼
push selected atom pairs together with a small artificial force (AFIR)
   │  keep the paths on which bonds changed
   ▼
locate the saddle: short string over the bond-changing window, then climb
   │  descend on both sides to see what the saddle connects
   ▼
reaction network: expand the products that were found, repeat
   │
   ▼
check: Hessian order → DFT and IRC → short trajectories → rate equations
```

## What it has done

Costs are counted in *forwards*: one energy-and-force evaluation of one structure.
Two random seeds (A / B) were run for each system.

**Finding known transition states**, compared with the ASE Dimer method on the same model:

| Reaction | Reference saddles | MLPATH found (A / B) | Dimer found (A / B) |
|---|---:|---:|---:|
| Cl⁻ + CH₃Cl (SN2) | 1 | 1 / 1 | not run in this comparison |
| OH⁻ + *t*-BuCl (E2) | 2 | 2 / 2 | 2 / 2 |
| Cyclopentadiene + acrolein (Diels–Alder) | 4 | 3 / 4 | 2 / 1 |

Mirror images count as the same saddle. MLPATH is more complete on the Diels–Alder case.
It is not generally faster: on E2 the order depends on the seed, and the Dimer hits on the
Diels–Alder case came earlier.

**A harder case: dimethoxycarbene + a cyclic enal (29 atoms).** Starting from the reactants,
both seeds found:

- half-chair entry saddles to the (2+1) cyclopropane. The lowest is 5.4 kcal/mol below the
  published boat saddle in DFT free energy;
- a direct entry to the (4+1) product;
- a rearrangement from (2+1) to (4+1), with a DFT barrier of 26.0 kcal/mol.

DFT level: M06-2X/def2-TZVP, SMD(toluene), 384 K. The search did not return the published
boat saddle itself. Full numbers are in [Results and limits (Chinese)](docs/guide/results.md).

## What does not work yet

- **Held-out test: 0 hits.** On six molecules from RGD1, no registered transition state was
  located. For one of them the registered product was found, but not its saddle. Most of the
  registered barriers are higher than the push used here is designed to cross.
- **No proof of completeness.** The search cannot tell you that nothing was missed. Reactions
  that its pushes cannot trigger stay invisible, however often the search is repeated.
- **One entry channel is unchecked.** In the carbene case, attack on the carbonyl carbon is
  slightly lower than the (2+1) entry on the MLP. It has no DFT check yet, so our predicted
  product distribution over time is provisional.
- **Barriers come from the model.** Use DFT for any barrier you intend to quote.

## Install

You need Python 3.10+ and an NVIDIA GPU for real searches.

```bash
git clone https://github.com/Cedrus810/MLPATH.git
cd MLPATH
pip install -e ".[mace,test]"
pip install -e explore
```

Then point the code at two things that are not in this repository:

| What | Where to set it | Needed for |
|---|---|---|
| MACE-POLAR-1-M checkpoint ([paper](https://arxiv.org/abs/2602.19411)) | `MODELS` in `benchmarks/b04_sn2_chloride/calculator.py` | everything below |
| [fast_macepolar](https://github.com/Cedrus810/fast_macepolar) (JAX evaluator) | `FAST_MACEPOLAR` in `benchmarks/afir_mc/run_mc_afir_batch.py` | `--evaluator jax`, network expansion, Hessian checks |

`env/openmm_dev.yml` lists the exact package versions behind our numbers.

## Run your first search

The SN2 reaction is the smallest example:

```bash
python benchmarks/afir_mc/run_mc_afir_batch.py \
    --system b04 --shell 2.0 --seed 20261023 --budget 30000 --out runs/my_first_search \
    --mode sc --sc-poses 64 --wave 32 --sc-split 1 --skip-start-min 1 --confirm-dedup 1 \
    --double-xx first --double-order class --reflow 32 --monomer-lib 1
```

Run the same command again to resume. Results are in `runs/my_first_search/`; start with
`summary.json`. To use your own molecules, read the output files, or expand a network, see
[Running MLPATH (Chinese)](docs/guide/running.md).

## What is in the repository

| Path | What it is |
|---|---|
| `explore/` | Search core: pushing, saddle location, networks, trajectories, rate equations |
| `benchmarks/afir_mc/` | Programs that run and score the searches |
| `src/prrs/` | PRRS, the earlier perturb-and-relax method, and the shared chemistry code ([guide](docs/PRRS_GUIDE.md)) |
| `pars/`, `mature/` | Path selection and trajectory diagnostics ([PARS](pars/README.md), [mature](mature/README.md)) |
| `docs/guide/` | Method, usage and results, written for readers (Chinese) |
| `docs/` (the rest) | Dated design notes and lab records, kept as they were written |

## License

[AGPL-3.0-only](LICENSE). Model checkpoints have their own licenses.
