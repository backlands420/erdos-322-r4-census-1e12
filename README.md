# Erdős #322: exact census of n = a^4+b^4+c^4+d^4 up to 10^12

Let u(n) be the number of unordered representations n = a^4+b^4+c^4+d^4 with 1 <= a <= b <= c <= d (k = 4 fourth powers),
and o(n) the number of ordered ones. **Partial finite result** (no asymptotic claim): for all n <= 10^12,

* unordered quadruples with sum <= 10^12: **28,226,341,202**; distinct n represented: **24,398,414,075**;
  sum of o(n) over n: 673,344,225,463;
* **maximum unordered count 23**, attained only at n = 857,035,074,819 (ordered count 540, also the maximum of o);
* first occurrences of each count m: 1@4, 2@259, 3@16578, 4@236674, 5@2147874, 6@3847554, 7@6576339, 8@13155858,
  9@328118259, 10@592417938, 11@677125218, 12@1701067683, 13@803898018, 14@12135621603, 15@5645172978, 16@11726851059,
  17@86353064658, 18@75916436274, 19@268197661683, 20@283015363554, 21@303510225123, 22@676952965458, 23@857035074819;
* histogram over n <= 10^12 (count: number of n): 1:21127832595 2:2806554428 3:389228060 4:61078670 5:10452003 6:2332119
  7:548571 8:252038 9:90920 10:29194 11:8442 12:4340 13:1698 14:617 15:213 16:101 17:36 18:19 19:5 20:2 21:2 22:1 23:1;
* 387,629 values of n have u(n) >= 8 (`results/candidates_u_ge_8.txt.gz`: n, u, o); the list for u >= 17 is
  `results/candidates_u_ge_17.txt`. Cumulative histograms and records at every multiple of 10^10: `results/census_checkpoints_every_1e10.txt`.

## What is new

The largest earlier range we know of: thealex9817 (erdosproblemaday.com v4aysq, 26 Dec 2026) to 10^11, maximum 18 at
75,916,436,274 (ordered 432), and David Balsa (zbiwts) to 10^10. Our checkpoint at n <= 10^11 reproduces their figures exactly
(distinct 2,445,622,285; entries 2,830,709,150; ordered total 67,210,007,619; maximum 18; histogram), and at n <= 10^10 the
published histogram. New: the range 10^11 < n <= 10^12 and records 19 (268,197,661,683), 20, 21, 22 and 23 for the unordered
count (the earlier maximum 18 is not the maximum any more).

## Method

`code/census4a.cpp`: windows of 2·10^9 integers with dense counters (u: 8 bits, o: 16 bits); for every a <= b <= c the
d with a^4+b^4+c^4+d^4 in the window are enumerated (d >= c) and each counter is incremented (atomic, OpenMP);
ordered weight 24/prod(multiplicities!). About one hour on 4 cores, 6 GB.
`g++ -O2 -march=native -fopenmp census4a.cpp -o census4a && ./census4a 1000000000000 2000000000`

## Checks (a different method, `review/censusB.cpp`; log in `review/referee_log.txt`)

* total number of quadruples with sum <= N (count of d for each (a,b,c), no windows): 284,502,727 (10^10),
  2,830,709,150 (10^11), 28,226,341,202 (10^12), equal to the census totals;
* exact histograms of two windows of width 10^10 ([8.5·10^11, 8.6·10^11] and [9.9·10^11, 10^12]) recomputed with a
  different decomposition (pair (a,b) plus pair (c,d), b <= c, pairs sorted by value, dense counter): identical to the
  differences of the census checkpoints, every entry, including the unique 23 in the first window;
* 5,695 candidates (all 2,695 with u >= 13, plus 3,000 random with 8 <= u <= 12) recomputed one by one by a 2-sum
  lookup over pair sums: no mismatch;
* internal identities: sum of hist = distinct, sum of m·hist(m) = entries = total quadruples.

## Not checked

No second full run of the census to 10^12 by the referee method (two windows, totals and candidates only); the histogram
outside those windows rests on census4a. No formal proof. The bounded maximum says nothing about whether r_4(n) > n^c
infinitely often. Novelty: on 26 December 2026 we read the submissions on #322 at erdosproblemaday.com (qb4529, zbiwts,
v4aysq); erdosproblems.com not read. We may have missed something.

Tools: Claude (Anthropic) wrote the programs, checks and text, directed by backlands420. No human checked the mathematics.

Second session (before publishing): SHA256SUMS all OK; recomputed u(n) and o(n) by an independent pair-sum script for the eight values with u ≥ 20 and four random candidates with u = 8 (all equal) and for 857,035,074,819 ± 1 (both 0); checked that every one of the 100 checkpoints satisfies sum(hist) = distinct and sum(m·hist) = entries, and that the 10^10 and 10^11 checkpoints equal Balsa's and thealex9817's published totals.
