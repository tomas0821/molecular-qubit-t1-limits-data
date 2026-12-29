"""The constructed cases (section counter) of p2_checks.py with the threshold 6.2 and the energy grid of p3.py, as in the manuscript; p2_checks.py alone uses 3.84. Arg: section name."""
import sys,p2_checks as p,p3
d=list(p.cap.__defaults__);assert d[3]==3.84 and len(d[2])==50;d[2]=p3.G;d[3]=6.2;p.cap.__defaults__=tuple(d)
getattr(p,sys.argv[1])()
