# Order-twelve census: original run

[ex12flag.c](ex12flag.c) is the engine of the first exhaustive run (Section 4 of the article). For a σ-orbit representative
and a first-column image it traverses all 11! column permutations of the fixed representative and tests a regular polar
flag over GF(1,000,003) at the identity frame, falling back to random signed-permutation frames. Its random stream is
seeded by `(σ index, first column)`, so each slice is deterministic.

~~~sh
cc -O2 -o ex12flag ex12flag.c
cp ../inputs/h12.txt ../inputs/sig.txt .
./ex12flag 0 0        # one slice; the full run is the 60 slices s = 0..4, f = 0..11
~~~

The summary line of each slice in the original run is in [../archive/logs/A30/ex12flag.log](../archive/logs/A30/ex12flag.log);
[ex12flag_s0_f0.expected](ex12flag_s0_f0.expected) is the line for slice (0, 0). The archived run produced at least one
successful frame per labeling. It does not by itself prove the two-component statement: that is the independent census in
[../independent-review/phase6aa-audit/census](../independent-review/phase6aa-audit/census/README.md), with its own replay
script.

[ex12_certificates_sample.tar.xz](ex12_certificates_sample.tar.xz) holds the certificates the run wrote at a fixed stride
(`cert_*`) and every frame change (`fallback_*`), 12,000 records in all. [verify_cert.py](verify_cert.py) recomputes every flag condition from the
recorded choices in Python, independently of the C code.
