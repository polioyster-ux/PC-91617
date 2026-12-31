# A sharp four-bit entropic uncertainty bound in dimension four

Nataliya Polikarpova · Faculty of Physics, M.V. Lomonosov Moscow State University · [ORCID](https://orcid.org/0009-0001-4898-207X)

[Read the paper (PDF)](Article.pdf) · [LaTeX source](Article.tex)

Manuscript for [Physics Commons PC-91617](https://github.com/OpenRSI-Foundation/physics-commons/issues/15871). The [acceptance comment](https://github.com/OpenRSI-Foundation/physics-commons/issues/15871#issuecomment-8250917419) assigns the permanent number to the proposed question.

For every four-dimensional density matrix and all five independent phases, the sum of the four measurement entropies is at least four bits. The uniform constant is attained. This proves [Scacchetti's Conjecture 4.3](https://arxiv.org/abs/2612.00039), including the cases in which the pairwise estimate drops to three bits.

## Reading the proof

Article.tex and Article.pdf contain the full analytic argument. Section 2 identifies the two-dimensional subspaces of each measurement. Lemma 1 controls the first outcomes by conditioning on a commuting parity and summing even moments. Lemma 2 bounds a conditional entropy deficit by interpolation on a square. Lemma 3 proves a scalar entropy bound by concavity and two rational estimates. No part of the proof requires numerical sampling.

## Reproduction

Run in this directory.

```sh
tectonic -X compile Article.tex --untrusted
python -I verify.py
python -I sample.py
python -I edges.py
```

The LaTeX source is self-contained and also supports two passes with pdfLaTeX. The exact checks use the Python standard library. The separate sampling script uses NumPy and seed 15871. Its last digits can vary across platforms. The recorded outputs are checks.txt and samples.txt.

The exact script checks the operator identities, the affine column relations, the equality example, the polynomial corners and the scalar constants. The additional script edges.py compares the entropies directly using integer products. The 159,744 cases include 2,368 equalities. See edges.txt. These scripts are supplementary checks. The analytic proof is in the manuscript. OpenAI Codex (GPT-6) assisted with the proof, manuscript and checks. See [the work log](log.md) for the scope of the public search and the checks performed.
