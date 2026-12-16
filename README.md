# The Boundary Replaces Infinity — Validation Archive

### Computational validation for *Relational Lysis and Burgers' Equation without the Continuum*

**Author:** Dr. David Swanagon
**Affiliation:** ORCID: 0009-0005-9506-4609, Dallas, Texas, United States

---

## 📄 Read the paper

The manuscript is **not** hosted in this repository. It is published open access:

| | |
| --- | --- |
| **Zenodo** | Swanagon, D. (2026). The Boundary Replaces Infinity: Relational Lysis and Burgers' Equation without the Continuum (Version 1). Zenodo. https://doi.org/10.5281/zenodo.25306674 |
| **ResearchGate** |https://www.researchgate.net/publication/419419912_The_Boundary_Replaces_Infinity_Relational_Lysis_and_Burgers'_Equation_without_the_Continuum|

This repository contains only the experiments behind the paper's appendices and their recorded output, so that any claim in the paper can be re-run and checked independently.

---

## 1. What the paper claims

That **the boundary replaces infinity**.

A boundary assertion and the relational structure it forces are all that is needed to resolve a partial differential equation. Infinity, and the continuum built on it, are idealizations overlaid on the problem; neither is required by it. The paper shows this on the inviscid Burgers equation: the problem is asserted as a finite boundary — parcels with position counts and signed unit counts at a stated resolution, the stage a ratio of counts — and every step after the assertion is forced by it and cited to the Relational Lysis primitive architecture by a closed dependency chain. Five theorems follow, each measured by a protocol in this archive.

**The calculation is forced, not modelled.** Relational Lysis is primitive. The finite-particle (sticky-particle) model of the literature postulates that particles move freely, stick on contact and keep their momentum, and treats the result as an approximation of the continuum. Here nothing is postulated: the act of distinction forces each of those rules, and the classical model, run independently on exact numbers, returns the boundary calculation's configuration exactly on every instance tested.

**The calculation itself.** For *M* parcels at position counts *P*ᵢ = 2*i* + 1 carrying signed unit counts *U*ᵢ at resolution *Q*, the answer at stage *k* is read in one pass. The free address of each parcel is *P*ᵢ + *k* *U*ᵢ / *Q*. Wherever a block stands ahead of the block after it, the two are composed into one block at the centre of its members' free addresses. The addresses that remain are the answer. Integers are added, multiplied and compared; nothing else is done.

Three consequences are measured here rather than asserted:

**It is exact, and it passes the classical tests with no added rule.** The answer is a ratio of integers at every stage. The Riemann shock is reproduced exactly, the rarefaction arises with no meeting and no expansion shock, merging shocks are exact, and the Rankine–Hugoniot relation holds within a derived bound — with no entropy condition, no vanishing-viscosity limit, no grid, no step restriction and no limiter.

**The information is stored in the boundary.** The answer is read at its final address in at most 15*M* − 7 operations at any stage, however many meetings lie before it; no intermediate stage is formed. Reading the answer at *t* = 600 costs 14,069 operations where a grid scheme must take 267,522 time steps.

**It is more accurate and easier to compute.** Measured against the continuum's own exact solution, the address read stands closer than Godunov, Lax–Friedrichs and MUSCL at every asymmetric row, and it is read with 158 to 9,180 times fewer operations than those schemes. On the Toda lattice, under predictions registered and hashed before any comparison, the boundary reproduces the exact soliton to within its stage resolution while the Korteweg–de Vries continuum misses its shape by the full amplitude once the soliton narrows to the spacing between masses.

## 2. Foundational papers

This work rests on the Relational Lysis framework:

* Swanagon, D. (2026). *Relational Lysis: The Primitive Architecture of Structure, Constants, and Physical Law.* Zenodo. https://doi.org/10.5281/zenodo.21496929 — cited as **P1**
* Swanagon, D. (2026). *Relational Lysis and the Necessity of Geometric Solved States: A Structural Resolution of the Yang–Mills Mass Gap.* Zenodo. https://doi.org/10.5281/zenodo.19116249 — cited as **P2**
* Swanagon, D. (2026). *Relational Lysis and the Three-Body Problem: A Deterministic Derivation of Newtonian Gravity and General Relativity from Solved-State Geometry.* Zenodo. https://doi.org/10.5281/zenodo.19144445 — cited as **P3**
* Swanagon, D. (2026). *Relational Lysis and Computational Efficiency: An Introductory Examination of the P vs NP Problem Using Relational Structure.* Zenodo. https://doi.org/10.5281/zenodo.23305964 — cited as **P4**
* Swanagon, D. (2026). *Relational Lysis and Computational Efficiency II: The Resolution of 3-SAT by Boundary Assertion.* Zenodo. https://doi.org/10.5281/zenodo.23401824 — cited as **P5**

## 3. Contents

```
Scripts/            the eleven experiment programs, one per appendix, plus the
                    three modules they share and the registered Toda record
Experiment Logs/    recorded output of each program, as published
LICENSE
```

The three shared modules are not experiments. `Scripts/rl_core.py` is the arrival, in counts and ratios only; `Scripts/methods.py` implements the classical grid schemes and the classical sticky-particle model and imports no Relational Lysis module, which Appendix G checks; `Scripts/common.py` holds the asserted data and the table output, so that every protocol reads the same assertion. All three must stay beside the programs.

`Scripts/I_toda_prereg.json` holds the inputs and the four predictions of the Toda example, and `Scripts/I_toda_prereg.sha256` its SHA-256, recorded before any comparison. `I_toda.py` refuses to run if the record does not match its hash.

## 4. Running the experiments

Python 3.8 or later. No third-party dependencies.

```bash
python3 -I Scripts/A1_withdrawal.py
python3 -I Scripts/A2_gap.py
python3 -I Scripts/B_weights.py
python3 -I Scripts/C_coincidence.py
python3 -I Scripts/D_symmetric.py
python3 -I Scripts/E_moving.py
python3 -I Scripts/F_resolution.py
python3 -I Scripts/G_solvers.py
python3 -I Scripts/I_toda.py
python3 -I Scripts/K_stress.py
python3 -I Scripts/H_mutation.py
```

Each program is self-contained, resolves its own paths, uses fixed seeds, prints its structural output followed by its verdicts, and exits non-zero if any check fails. They may be run from any working directory. Output should match `Experiment Logs/` exactly, apart from the elapsed-seconds column that Appendix G prints beside the classical schemes, which is a figure of the machine and carries no verdict. H is run last and takes the longest, since it runs the protocols once per injected fault.

## 5. What each experiment establishes

| Program | Appendix | Establishes |
| --- | --- | --- |
| `A1_withdrawal.py` | A.1 | **The continuum is an unnecessary overlay.** The continuum's objects — the derivative, the limit, rendered real magnitudes, the completed collection of points — are withdrawn singly and cumulatively. The classical resolution fails at the first withdrawal in every row; the boundary resolution completes in every row with the identical answer. |
| `A2_gap.py` | A.2 | **Identical where anchored, different where infinity is used.** The finite answer is fixed by two exact routes that share no code, then the continuum and the grid schemes are measured against it along the stage, the positional count and the value resolution. |
| `B_weights.py` | B | **The solved state and the forced operator.** The solved state of every meeting in exact rational arithmetic; the operator's symmetry, zero row sums and single uniform mode, for both realizations of the relational weights. |
| `C_coincidence.py` | C | **No coincidence before the meeting stage.** Every adjacent separation is positive before the first meeting; the continuum's gradient catastrophe is the limit of the first meeting stage, not a stage of the problem. |
| `D_symmetric.py` | D | **Arrival at the address of zero.** Antisymmetric data exhaust where opposite units stand at one address; one aggregate holding every parcel rests at the address of π; the ledger closes; the result is independent of the order of arrival. |
| `E_moving.py` | E | **The aggregate.** Asymmetric data: the arrival equals the independent order projection parcel by parcel, the signed count is conserved exactly, and wrong aggregate laws are shown to fail. |
| `F_resolution.py` | F | **Resolution is fixed by the assertion.** The order of meetings is fixed by the asserted resolution; every meeting falls on a whole count at a finite stage unit; the binding constant is bracketed exactly. |
| `G_solvers.py` | G | **Side by side with the classical solvers.** The reading against the full arrival at every row; Godunov, Lax–Friedrichs, MUSCL and the classical sticky-particle model, charged under one convention; accuracy against the exact entropy solution; the ceiling of 15*M* − 7 operations from *t* = 3 to *t* = 600. |
| `I_toda.py` | I | **Exact against an exact theorem.** The Toda lattice against its exact one-soliton solution at five widths, with the Korteweg–de Vries continuum beside it, under four predictions registered and hashed before any comparison. |
| `K_stress.py` | K | **The method under the classical tests.** The worked example of the paper; the Riemann shock and rarefaction; merging shocks; a shock overtaken by a rarefaction; the Rankine–Hugoniot bound on every aggregate; and the arrival, the reading and the classical sticky-particle model on 409 instances, all in exact arithmetic. |
| `H_mutation.py` | H | **The audit of A.1–K.** Twenty-nine faults injected one at a time, each of which must be caught by a named protocol; every protocol shown to refuse an empty assertion; every log shown identical across hash seeds. |

## 6. Current verdicts

```
APPENDIX A.1    13 checks pass
APPENDIX A.2    87 checks pass
APPENDIX B      32 checks pass
APPENDIX C      18 checks pass
APPENDIX D      29 checks pass
APPENDIX E      30 checks pass
APPENDIX F      12 checks pass
APPENDIX G      62 checks pass
APPENDIX I      17 checks pass
APPENDIX K      40 checks pass
APPENDIX H      31 checks pass
               371 total
```

Full output for each is in `Experiment Logs/`.

## 7. Falsifiability

The paper states its failure modes explicitly, each targeting a distinct item of its dependency chain and each tested by a named protocol here. Failure of any protocol in Appendices A.1–K is a direct refutation, and this archive exists so that the attempt costs one command.

One standing criterion of the framework belongs here, because this is where it would fail first. Relational Lysis is primitive and the classical methods are downstream projections of it, so a relational resolution can never cost more than its own projection at the same resolution. Should a classical method be shown to beat the boundary reading on some assertion, the conclusion is that the asserted boundary was incomplete — not that the framework is wrong.

## 8. Citation

If you use this work, please cite the paper rather than the repository.

## 9. License

See `LICENSE`.
