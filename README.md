# The approximation ratio of M-SERPT exceeds two

Yitzchak Shmalo, The Hebrew University of Jerusalem.

## Abstract

In the M/G/1 queue with unknown job sizes the Gittins policy minimizes the mean response time, and Scully,
Harchol-Balter and Scheller-Wolf showed that the much simpler policy M-SERPT (monotonic shortest expected remaining
processing time) is within a factor 5 of it. They
conjectured that the right factor is 2. We show that it is larger: over service laws with finite support and loads
below one, the ratio of the mean response time of M-SERPT to that of Gittins has supremum at least
(24 − log 13)/(13 − log 13 − 1/13) > 2.0693, and the same holds for bounded laws with a continuous density. In the
laws used, the mean residual life reaches a new maximum at every atom of each block, so M-SERPT gives every atom its
own priority band, while a policy with one band per block has, in the limit, less than half its mean response time. The load tends
to one along the family. One explicit law with 40 001 atoms has ratio above 2.0024, by exact computation.

Archived at Zenodo: https://doi.org/10.5281/zenodo.25090975

## Files

- `mserpt-ratio-above-two.tex`, [`mserpt-ratio-above-two.pdf`](mserpt-ratio-above-two.pdf): the paper.
- `exact_ratio.py`: the exact computation for the explicit law (Python, standard library only). Run
  `python exact_ratio.py` (default: v = 13, K = n = 200; about ten minutes). It builds the law in rational
  arithmetic, checks that its mass and mean are exactly 1 and that 1 − ρ = 13^−200, checks the band formula against
  the Pollaczek–Khinchine mean, and evaluates both mean response times with every term rounded against the claim.
- `exact_ratio.out`: its output.

## Funding

Supported by the European Research Council (ERC) under the European Union's Horizon Europe research and innovation
programme (grant agreement No. 101041711), the Simons Foundation (Collaboration on the Mathematical and Scientific
Foundations of Deep Learning), Heights Labs, Convex Nexus Capital, the Israel Science Foundation (grant 2258/19 and
ISF Grant 4101/25), and Axia through the BRAG Research Partnership. Computational resources were provided in part by
Google Cloud through its education credits program (credit 530550103).
