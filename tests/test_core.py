import json
import unittest
from copy import deepcopy
from pathlib import Path
from fractions import Fraction as F
from crystalform import analyze, verify, readings


def load(name):
    return json.loads((Path(__file__).resolve().parents[1]/"examples"/(name+".json")).read_text())


class ExactTests(unittest.TestCase):
    def test_m10(self):
        for name in ("original","narrow"):
            for d in analyze(load(name)).values():
                self.assertEqual(d["status"],"no_exact_match")
        result = analyze(load("masking"))
        self.assertEqual(result["A"]["witness"],load("witness"))
        self.assertEqual(result["B"]["status"],"no_exact_match")

    def test_all_controls(self):
        for i in range(1,51):
            p=F(i,100)
            r=analyze(load("masking"),p)["A"]
            self.assertEqual(verify(r["witness"]),[[str(k),str(v/2)] for k,v in enumerate([1-p,1-p,p,p])])

    def test_reject_invalid_share(self):
        for v in ("0","nan","1/0",1,True,0.4,"-1"):
            with self.assertRaises(ValueError):
                analyze(load("masking"),v)

    def test_mutations(self):
        for edit in [
            lambda w:w.update(share="1/3"), lambda w:w.update(hidden="B"),
            lambda w:w["mixture"][0].__setitem__(1,"1/2"),
            lambda w:w["rival"][1].__setitem__(1,"19/10"),
            lambda w:w["mixture"][0].__setitem__(2,"-1/2"),
            lambda w:w["model"]["A"].update(shifts=[4,0]),
            lambda w:w["model"]["B"]["lines"][0].__setitem__(0,"0.1"),
            lambda w:w["model"]["A"]["lines"][1].__setitem__(0,0),
            lambda w:w["model"]["A"]["lines"][0].__setitem__(1,"1/3"),
            lambda w:w["rival"][0].__setitem__(0,"X"),
            lambda w:w.update(format="wrong")]:
            w=load("witness")
            edit(w)
            with self.assertRaises(ValueError):
                verify(w)

    def test_exact_endpoint(self):
        m=load("masking")
        m["B"]["shifts"]=[0,2]
        self.assertEqual(analyze(m)["A"]["status"],"exact_match")
        m["B"]["shifts"]=[0,"1.99999999999"]
        self.assertEqual(analyze(m)["A"]["status"],"no_exact_match")

    def test_residue(self):
        m=load("masking")
        m["A"]["shifts"]=["-2/3","-1/3"]
        m["B"]["shifts"]=["-1/2","3/2"]
        w=analyze(m)["A"]["witness"]
        self.assertEqual(w["mixture"][0][1],"-1/2")
        verify(w)

    def test_reverse_and_unequal_weights(self):
        m=load("masking")
        m["A"],m["B"]=m["B"],m["A"]
        self.assertEqual(analyze(m)["B"]["status"],"exact_match")
        m["A"]["lines"]=[[0,"1/3"],[1,"2/3"]]
        m["B"]=deepcopy(m["A"])
        for d in analyze(m).values():
            verify(d["witness"])

    def test_transition(self):
        m=load("third")
        hit=analyze(m,"1/3")["A"]
        self.assertEqual(hit["max_share"],"1/3")
        self.assertEqual(len(verify(hit["witness"])),6)
        self.assertEqual(analyze(m,"333334/1000000")["A"]["status"],"no_exact_match")

    def test_budget(self):
        m=load("masking")
        m["A"]["shifts"]=[0,100000]
        m["B"]["shifts"]=[0,100000]
        self.assertEqual(analyze(m)["A"]["status"],"unknown")

    def test_readings(self):
        for p,status,n in [("5e-10","at_most",13),("1e-11","minimum",14),
                           ("5e-13","minimum",15),("25e-15","minimum",16),
                           ("1e-14","at_least",17)]:
            self.assertEqual(readings(p),dict(status=status,bins=n))

    def test_boundaries(self):
        limits=json.loads((Path(__file__).resolve().parents[1]/"crystalform/limits.json").read_text())
        for row in limits:
            low,high=map(F,[row["lower"],row["upper"]])
            self.assertLess(low,high)
            self.assertEqual(readings(high)["status"],"boundary_uncertain")
            self.assertEqual(readings(low)["bins"],row["bins"]+1)
