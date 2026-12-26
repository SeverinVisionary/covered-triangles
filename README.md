# How Big a Triangle Can You Cover? Complete proof and programs

Supplement to the paper "How Big a Triangle Can You Cover? Exact Answers for 6 and 7 Triangles and for 11 to 14 Discs" by Hanyu Yang.

**Result.** The largest equilateral triangles that can be covered by 6 and 7 unit triangles (sides 7/3 and 5/2) and by 11, 12, 13 and 14 unit discs.

The paper explains the result and the idea of the proof. This repository has the rest.

## Files

- `proof/covering-proof.pdf`: the complete proof. The LaTeX source is next to it.
- `programs/`: the programs, the data and their description, `programs/README.md`.
- `SHA256SUMS`: checksums of all files. `./check_files.sh` compares them.

## Check the computer part

Run `cd programs && ./verify.sh WORKDIR`. Time: one to two hours on four cores; `quick` takes about five minutes. What each step needs is in `programs/README.md`.

## How this was made

The arguments, the programs and the text were produced by large language models (Claude, by Anthropic), directed by the author, and reviewed by such models. No person has checked the proof. It has not been peer reviewed.

## Licence

Everything in `programs/`: MIT. Everything else: CC BY 4.0. See `LICENSE`.
