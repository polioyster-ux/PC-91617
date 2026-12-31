# PC-91617 work record

31 December 2026, UTC. Technical summary for the draft, with reproducible checks. No full session export is included.

- 09:56–09:58. Read the original matrices, equality example and source link in Physics Commons proposal #15871. Checked its public discussion and searched open and closed issues for the four-bit question. The proposal had one automated acknowledgement and no public solution was located.
- 09:58–10:02. Tested conditional binary entropy estimates in Python with NumPy. A bound based only on unconditional biases did not control the low-probability branch. The proof uses the conditional means of X1 in the two R sectors and the additional restriction on the S bias in (7).
- 10:02–10:04. Checked Conjecture 4.3 and the scope of the pairwise estimate in Scacchetti's paper. A search by source author and issue number returned only the proposal. Replaced numerical scalar checks by a chord bound in the squared bias. The two lower endpoints in the paper use the exact fractions 71/1024 and 440907/3512320.
- 10:04–10:07. Wrote Article.tex, compiled with Tectonic, inspected rendered pages and expanded the conditional measurement argument. Wrote verify.py. The operator identities, corner polynomials and rational constants passed. The three discriminants are -1/2, -19/64 and -1/32.
- 10:07–10:08. Ran the numerical tests with seed 15871. All 10,000 pure and 10,000 mixed samples passed, as did 128 equality cases and the four computational basis vectors. Outputs are included separately.
- 10:08–10:10. Rechecked the proposal, public registry and all-state GitHub issue search. The decision comment at 10:06 UTC assigned PC-91617 to the problem. Searches for PC-91617 and PC-091617 found the proposal alone. The acceptance comment confirms the problem number. It does not evaluate the manuscript. Updated the paper and inspected the final five pages.

## Pre-publication check

- 10:39–10:41 UTC. Compared the three matrices against the original proposal and reviewed the conditional measurement, even-power estimates, corner interpolation and endpoints. The cases p = 0 and p = 1/2 require no division by the smaller probability. Reran the exact checks and numerical samples from a separate directory.
- Added edges.py to test the statement directly without the Pauli reduction. Exhausting 156 normalized vectors up to global phase from nonzero vectors over {0, 1, -1, i, -i}, each at 1,024 phase tuples, gave 159,744 cases, 2,368 equalities and no violation. The final comparisons use integers.
- A fresh Tectonic build produced the same extracted text and rendered page images as the reviewed five-page PDF. The LaTeX source and original PDF were retained.

## Reproduction commands

```sh
tectonic -X compile Article.tex --untrusted --keep-logs
pdfinfo Article.pdf
pdftoppm -scale-to 1000 -png Article.pdf proof
python -I verify.py
python -I sample.py
python -I edges.py
```

The Python checks are supplementary. The paper includes the complete proof without relying on the samples or a particular implementation.
