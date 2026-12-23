Programs for "A rigorous tree-level upper bound on the R^4 coefficient in ten dimensions" (Arhan Canli, Quantavane)
https://github.com/arhancanli/quantavane-tree-level-r4-bound

Python 3.12 with python-flint 0.9.0, mpmath 1.4.1 and numpy 2.5.4 (numpy only for direct_check.py). Run them in this folder.
The proof needs groups A and B. Group C contains tests with samples; they prove nothing. Regions are those of the paper. Times are from a busy laptop.
A program that proves positivity prints one line that begins with RESULT or RESULT2 and contains the word "positive". Anything else is a failure.
fun32_final.json is the functional: exact coefficients in both forms of Table 1.

A. First program (ball arithmetic)
python3 bound.py                                              1 second     the constant as an exact fraction; equality of the two forms of the functional
python3 check.py fun32_final.json A 0 202 all                 25 seconds   region 1, J <= 200, all x
python3 check.py fun32_final.json A 202 352 200               50 seconds   region 1, 202 <= J <= 350, b <= 200
python3 check.py fun32_final.json A 352 502 200               2 minutes    region 1, 352 <= J <= 500, b <= 200
python3 check.py fun32_final.json B 502 200                   5 minutes    region 2, all J >= 502, b <= 200
python3 tail.py fun32_final.json 202 200 9                    2 seconds    region 3, all J >= 202, b >= 200

B. Second program (exact integers; intervals in region 3)
python3 verify2.py fun32_final.json A 0 202 all               1 second     region 1, J <= 200, all x
python3 verify2.py fun32_final.json A 202 352 200             15 seconds   region 1, 202 <= J <= 350, b <= 200
python3 verify2.py fun32_final.json A 352 502 200             50 seconds   region 1, 352 <= J <= 500, b <= 200
python3 verify3.py fun32_final.json B 502 200 0 4             30 seconds   region 2, intervals 0 to 3 of 100 in b (0 <= b <= 8); all J >= 502
   Run it also with 4 8, 8 12, ..., 96 100: 25 runs, 30 to 40 seconds each. Without the last two numbers it does all 100 intervals in one run.
python3 verify3.py fun32_final.json T 202 200 10              10 seconds   region 3, all J >= 202, b >= 200

C. Tests (floating point, samples)
python3 control.py                                            1 second     the type II tree amplitude satisfies the two sum rules with g0 = 2 zeta(3)
python3 test_ibp.py                                           15 seconds   integration by parts, the envelope and Lemma 4 at sample points
python3 direct_check.py fun32_final.json                      a few minutes direct evaluation of G_J(x) at many points; shares no code with the other programs
