# AI reading guide for APF Paper 8

[Read the current overview](../START_HERE.md) and [Paper 8 v2.19](https://admissibilityphysics.com/papers/paper-8/). Cite the exact edition [10.5281/zenodo.21793503](https://doi.org/10.5281/zenodo.21793503). [Citation notes](CITING.md) distinguish the paper, any supplement and the software.

## Follow the evidence

- Use [publication status](../PUBLICATION_STATUS.json) for the published edition and bundled source revision. The [repository map](repo_map.json) links to the [APF catalog](https://admissibilityphysics.com/corpus.json). Match the specific claim to the edition you read.
- For a calculation, inspect the local code or the matching revision of [APF Engine](https://github.com/Ethan-Brooke/APF-Engine). A dependency diagram visualizes the graph. A Python run checks its implemented calculation.
- For the quantum result, follow [The Quantum Chain V1.9](https://github.com/Ethan-Brooke/The-Quantum-Chain) and its [proof guide](https://admissibilityphysics.com/quantum-chain/#proof). Read the theorem statement and hypotheses before citing a result. The [record experiment](https://admissibilityphysics.com/#record-test) illustrates the chosen rules.

The Quantum Chain V1.9 proves five stages and the closing theorem for one drawn example in Spencer-Brown’s calculus. We specify the wiring, unit record cost and tests. Lean verifies reversible motion before recording and persistence of recorded answers in this system. The 31 readings document the choices and interpretation. The trace gives cost shares. Their interpretation as probabilities and the composition of independently prepared systems remain open.

## Working with this companion

[Original inventory, reading order and release assumptions](https://github.com/Ethan-Brooke/APF-Paper-8-Admissibility-Capacity-Ledger/blob/a4d1e777febb09f2df5ced57fda9866f53e3e2db/ai_context/AGENTS.md). The archived counts and priority rules apply only to that historical snapshot. For current questions keep the published hypotheses and the scope of each check explicit.

## 7. Seven things AI agents have actually gotten wrong on this project — don't repeat these

### 7.1 Don't conflate citation with positioning
Inserting `\cite{Foo}` at a claim site is a citation. Explaining how the paper's claim relates to Foo's result is positioning. When a reviewer asks for a literature review, a bibliography does not satisfy the request. See `AUDIT_DISCIPLINE.md` §2.

### 7.2 Don't conflate derivation with reinterpretation
Deriving $X$ from APF axioms is a derivation. Relabeling a known result $X$ in APF vocabulary is a reinterpretation. Both are valid moves, but they have different epistemic weight. Papers must mark which is which. See `GLOSSARY.md` under "epistemic tags."

### 7.3 Don't smuggle demotions of [P] theorems
If a proposed mechanism implicitly requires a [P] theorem to fail, acknowledge that explicitly and argue for the demotion. Do not present the mechanism as if the [P] theorem still held. The Grok H0 episode (see §5) is this failure mode.

### 7.4 Don't treat "resolved" as a completed status without verifying against current document state
Claude's history on this project includes declaring issues resolved, then being corrected by a follow-up audit reading the same source. Before claiming any issue is fixed, `grep` or `read` the actual document to verify. See `AUDIT_DISCIPLINE.md` §1.

### 7.5 Don't reflexively "fix" the H0 tension
See §5 above. APF's position on H0 is that the tension is a genuine falsification candidate. Phenomenological patches that silently rewrite load-bearing [P] theorems worsen the framework, not improve it.

### 7.6 Don't invent check function names
If you need to reference a check, `grep` `apf/bank.py` or read `apf/core.py` to confirm the name exists. A prior pass on Paper 0 referenced eight module names (`linear_algebra.py`, `quantum.py`, `algebra.py`, etc.) that don't exist in the canonical codebase. The fix was expensive.

### 7.7 Don't treat a second audit as redundant
If reviewer B raises the same concern as reviewer A, the convergent criticism is a stronger signal, not a weaker one. Check whether reviewer B raises new literature references, new terminological distinctions, or new empirical anchors. See `AUDIT_DISCIPLINE.md` §3.

## 8. Engagement discipline — how to work on APF honestly

- **The audit-response posture is default for any external proposal.** Read before responding. Verify claims against the current document. Name gaps before proposing fixes. Full read in `ai_context/AUDIT_DISCIPLINE.md`.
- **Code is truth; prose is guide.** When proposing changes, make sure the change is consistent with the running code. If the change would break a passing check, say so.
- **Scope matters.** Propose scope before executing substantive work. Don't ship a "targeted pass" when a structural rewrite is needed.
- **Epistemic tags are load-bearing.** [P] = internally derived; [P]+[I] = derived with external import closing classification; [P_structural] = structural identification; [Pred] = phenomenological prediction. See `GLOSSARY.md`.

## 9. Files in `ai_context/`

| File | Purpose |
|---|---|
| `AGENTS.md` | This file. Read first. |
| `FRAMEWORK_OVERVIEW.md` | APF in 5 minutes (axiom, PLEC, partition, chain, predictions). |
| `AUDIT_DISCIPLINE.md` | How to engage honestly on APF. Distilled from the audit-response skill. |
| `STARTING_PROMPTS.md` | High-value query templates known to work. |
| `GLOSSARY.md` | APF-specific terminology and epistemic tag meanings. |
| `HOW_TO_VERIFY.md` | Recipes for verifying any claim in this paper. |
| `THEOREMS.md` | Full bank catalog (342 theorems) with bundled-in-this-repo flags. |
| `theorems.json` | Same catalog in structured form — query/grep-friendly. |
| `derivation_graph.json` | The DAG as structured data (nodes + edges). |
| `OPEN_PROBLEMS.md` | Framework-level open questions (so you don't re-solve known-open ones naively). |
| `CITING.md` | How to cite the paper, the codebase, and the framework. |
| `PAPER_LINEAGE.md` | This paper's version history and what supersedes what on Zenodo. |
| `wiki/` | Curated subset of the APF Obsidian wiki (concept pages + canonical paper pages). |

## 10. Licensing and use

The code and documentation are MIT-licensed (see `LICENSE`). The manuscript and supplement are © the authors; they may be cited and quoted under normal scholarly practice. Cite using the formats in `ai_context/CITING.md`.
