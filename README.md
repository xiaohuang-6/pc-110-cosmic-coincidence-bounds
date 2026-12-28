# PC-110: Cosmic Coincidence Bounds & Primary-Source Audit

Verified partial-result package for **Physics Commons PC-110** (`PC-000110`: *"Why are matter and dark-energy densities comparable today?"*).

- **Author:** Xiao Huang (Duke University, ORCID `https://orcid.org/0000-0002-8680-7029`, `xiaohuang-6`)
- **License:** Text, proofs, and JSON data under CC BY 4.0; code and verification scripts under Apache-2.0 (`LICENSE`).
- **Full writeup:** [`proof.md`](proof.md)
- **Research log:** [`log.md`](log.md)
- **Redacted tool trajectory:** [`trace/events.jsonl`](trace/events.jsonl)

## Contents

| Path | Description |
| --- | --- |
| `proof.md` | Rigorous presentation of Theorems 1–6, tables, honest synthesis, and scope limits |
| `scripts/prove_theorem_1.py` | ZWS99 tracker identities, autonomous stability, overshoot, basin floor, tuning, and $w_Q$ bound |
| `scripts/prove_theorem_2.py` | CP26 LPDE exact quadratic, radiation-inclusive $w_{\mathrm{eff}}$/crossing/$q$, conditional eventual-acceleration & Big-Rip, contraction, ST `Eq. (30)` audit |
| `scripts/prove_theorem_3.py` | CP26 exact Yukawa step-halo solution, gradient ratio, conditional Gauss-law/extended-average, unit summed-volume radius, `Eq. (B19)–(B20)` audit |
| `scripts/prove_theorem_4.py` | SG26 IDE exact verification, $Q_1$ Trilemma, $Q_2$/$Q_3$ positivity & attractors, Table 4 & $H_0$ tension checks |
| `scripts/prove_theorem_5.py` | Weinberg (1987) exact `500/729` bound and unified coincidence windows ($\Delta\ln a$, $\Delta t/t_0$, `P_SFR`) |
| `scripts/audit_literature.py` | Primary-source audit (`8` sources) and errata split (`10` `checked_by_calculation`, `8` `manual_reading_only`) |
| `scripts/cross_check.cpp` | Independent `C++17` (`long double`) verifier compiled with `-Wall -Wextra -Werror` |
| `scripts/check_all.py` | Master verifier: refuses `-O`/`PYTHONOPTIMIZE`, checks `manifest.json`, zero `.pyc`, leaks, math balance, `C++17` replay, `30` tamper tests |
| `data/*.json` | Certified JSON outputs (`SymPy 1.14.0`, `python-flint 0.9.0` Arb `85` dps, `mpmath 1.4.1` `80` dps, `C++17`) |
| `manifest.json` | SHA-256 and byte counts for all tracked files |
| `verify.sh` | Deterministic offline replay entry point |

## Quick Verification

```bash
bash verify.sh
```

Expected output ends with:

```text
PC-110 VERIFICATION OK
MANIFEST_CHECK=PASS
PYC_COUNT=0
LEAK_HITS=0
THEOREM_1_ZWS99=PASS
THEOREM_2_LPDE_BG=PASS
THEOREM_3_LPDE_HALO=PASS
THEOREM_4_IDE=PASS
THEOREM_5_MEASURES_WEINBERG=PASS
THEOREM_6_AUDIT=PASS (sources=8, calc=10/10, manual=8, desi_diffs=3)
CPP17_REPLAY=PASS (byte-identical C++17 replay)
TAMPER_SUITE=30/30 CAUGHT
MD_MATH_BALANCED=3
```

To regenerate all JSON outputs from scratch (Python 3.13 + `sympy`, `mpmath`, `python-flint`, `numpy` + `g++`):

```bash
PYTHONDONTWRITEBYTECODE=1 bash -c '
  for s in prove_theorem_1.py prove_theorem_2.py prove_theorem_3.py prove_theorem_4.py prove_theorem_5.py audit_literature.py; do
    python3 -B "scripts/$s"
  done
  g++ -O2 -std=c++17 -Wall -Wextra -Werror scripts/cross_check.cpp -o /tmp/pc110_cc && /tmp/pc110_cc && rm -f /tmp/pc110_cc
'
```

Note that `python3 -O scripts/check_all.py` is intentionally refused so assertions cannot be stripped.
