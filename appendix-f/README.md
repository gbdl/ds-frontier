# Appendix F wall gauge field checks

Run the commands below from this directory. The Python check reads the coroots in `OM5/BundleLevel.lean` and compares all 36 entries of the normalized trace matrices using integer arithmetic. It needs only Python 3.

```sh
python3 check_root_traces.py
```

The final line should report that all 36 entries agree, with `Tr248/30 = Tr27/3`.

## Lean proofs

Install Git and the Lean toolchain manager [elan](https://lean-lang.org/install/). The first build downloads Lean 4.35.0 and mathlib at commit `56a005855ea17e0b0958f73ec801ae140b0a1679`. Keep the supplied `lean-toolchain` and `lake-manifest.json` when checking the paper.

```sh
lake exe cache get
lake build CheckBundle WallLevelChecks
for module in CheckBundle WallInvariantForms WallTraceReduction GenericWallBackground
do
    lake env lean "$module.lean"
done
```

- `CheckBundle.lean` prints seven theorem statements and their axiom dependencies. They include `OM5.BundleSection24.integral_wall`, which gives the two wall periods and the joint flux congruence, and `OM5.BundleCanonical.compatible_wall`, whose physical comparison assumes the stated restriction laws.
- `WallLevelChecks` builds `GenericWallBackground.lean`, `WallTraceReduction.lean`, and `WallInvariantForms.lean` together with their imports. Running these three files prints six more axiom reports, including `generic_wall_background` and `generic_wall_trace_reduction`. The four files give 13 reports in total. Inspect the reports for unexpected axioms, including `sorryAx`. Standard Lean axioms include `propext`, `Classical.choice`, and `Quot.sound`.

## Scope and integrity

Appendix F describes the wall gauge field statements and their inputs. Additional modules give conditional arithmetic results. In particular, the EFT bounds used in those modules remain inputs. The [equation guide](../Lean-equations.md) links the labels in the documentation to the paired paper.

Run `sha256sum -c SHA256SUMS` or `shasum -a 256 -c SHA256SUMS` from this directory to check the distributed files.
