# Two-way distillation from a covariance matrix · PC-90334

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributors (50% each).

[Paper](proof.pdf) · [Markdown source](submission/proof.md) · [Development log](log.md) · [Selected redacted action record](trace/actions.jsonl)

A quantitative partial solution. Equation (1) gives an explicit positive lower bound everywhere on the NPT side, with exponent 3.8263778226… in the partial-transpose symplectic gap at bounded energy. A local filter converts a negative eigenvalue of a two-dimensional block to a Bell excess with success probability accounted for. A fixed distribution of errors can be restored using local permutations at every recurrence step. Section 5 optimizes only the threshold exponent of this restricted prescription.

Section 6 gives five separately filtered examples. In A the certified achievable rate exceeds 0.009252746 ebits per copy, compared with 0.003453743 (rounded) from the proposal script. This does not determine the exact mixed-state entanglement or optimize over LOCC.

## Reproduce

From the repository root, with Python 3.12 (standard library only for the proof arithmetic):

```sh
python3 -B submission/check.py
```

Compare [check_output.txt](check_output.txt). The endpoints printed as integers must be multiplied by the displayed power of ten. The script uses only rational enclosures. It checks uncertainty, strict NPT, the five rates, a reversed-word control, the scalar bounds and a near-PPT positive example. It is supplemental to the proof, not a general-purpose rate validator.

For independent numerical comparisons with Qingyun Qian's original calibration (tested with NumPy 2.5.5 and SciPy 1.18.1):

```sh
curl -fsSL https://raw.githubusercontent.com/QingyunQian/OpenProblemHunter/439520ec2ebf7bb07d8052cdbc7f79704f131855/proposals/two-mode-gaussian-distillable-entanglement/verify.py -o verify.py
sha256sum verify.py
# 97cb9855a5172e74f279bc87710865bb0f7a14b2b1627ad2ffa1f82880597012
python3 -B submission/circuit.py verify.py
python3 -B verify.py
python3 -B verify.py --check-json submission/A.json
```

Repeat the final command for B to E. Compare [unitary and random checks](circuit_output.txt), [five calibrations](calibration.txt) and [A–E bracket responses](candidate_output.txt). Timings and roundoff can vary. The JSONs use the proposal's floating-point covariance format and test a rate inside a bracket, **not** an assertion of equality. The exact inputs and proof of achievability are in the paper and check.py.

To typeset with Pandoc and TeX Live:
```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

The action record is a selection of timestamped technical commands, draft excerpts and abbreviated tool outputs from the Codex session; private and unrelated material is excluded. It is not a full transcript. Early drafts and search encodings there are superseded by the files in submission/. OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, proof development, code and writing.

## Sources

1. Q. Qian, [proposal #3034, PC-90334](https://github.com/OpenRSI-Foundation/physics-commons/issues/3034), [verification program (fixed revision)](https://github.com/QingyunQian/OpenProblemHunter/blob/439520ec2ebf7bb07d8052cdbc7f79704f131855/proposals/two-mode-gaussian-distillable-entanglement/verify.py).
2. R. Simon, [Peres-Horodecki criterion in continuous variables](https://arxiv.org/abs/quant-ph/9909044), two-mode case.
3. G. Giedke, L.-M. Duan, J. I. Cirac and P. Zoller, [Distillability Criterion for All Bipartite Gaussian States](https://arxiv.org/abs/quant-ph/0104072).
4. D. Deutsch et al., [Quantum privacy amplification](https://arxiv.org/abs/quant-ph/9604039), Eq. (7).
5. I. Devetak and A. Winter, [Distillation of secret key and entanglement](https://arxiv.org/abs/quant-ph/0306078), Theorem 10.
6. F. A. Mele, L. Lami and V. Giovannetti, [Maximum tolerable excess noise in CV-QKD and improved lower bound on two-way capacities](https://arxiv.org/abs/2303.12867).
7. M. Barber and S. Pirandola, [Improved lower bound for the two-way-assisted quantum capacity of the bosonic thermal-loss channel](https://arxiv.org/abs/2609.27792), Bell permutations and protocol search.
8. S. Pirandola, M. Barber, L. Banchi and G. Spedalieri, [Two-way quantum and secret-key capacities of bosonic channels](https://arxiv.org/abs/2612.27191), reduction to state distillation.
9. M. Barber and S. Pirandola, [Heuristic Lookahead Distillation Protocol Search](https://arxiv.org/abs/2608.13644), qubit protocols.
