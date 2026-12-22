import unittest
from itertools import product
from math import exp,log
from reference import canonical,signatures,upper_logp,separated_lower

class Tests(unittest.TestCase):
    def setUp(self):
        self.rows = [(i, '+' if i%3==0 else '-', 'anon'+str(i%5)) for i in range(-10,11)]
    def test_reverse(self):
        alt = [(-i,'-' if s=='+' else '+',f) for i,s,f in self.rows]
        self.assertEqual(canonical(alt),canonical(self.rows))
    def test_ignores_center_family(self):
        alt = [(i,s,'hidden' if i==0 else f) for i,s,f in self.rows]
        self.assertEqual(canonical(alt),canonical(self.rows))
    def test_counts(self):
        sig = list(signatures(canonical(self.rows)))
        self.assertEqual(len(set(sig)),325)
        self.assertEqual([sum(x[0]==k for x in sig) for k in ('pair_pos','two_pos','block')],[20,190,115])
    def test_short(self):
        with self.assertRaises(ValueError):
            list(signatures(canonical(self.rows[1:])))
    def test_exact(self):
        sets = [(1,0,5),(0,2,3),(1,1,1),(0,0,2),(1,2,6)]
        options = [[1]*(z+c)+[0]*(1+m-z-c) for z,c,m in sets]
        sums = [sum(x) for x in product(*options)]
        self.assertAlmostEqual(exp(upper_logp(sets)),sum(x>=3 for x in sums)/len(sums))
    def test_uninformative(self):
        self.assertEqual(upper_logp([(0,0,5),(1,5,5)]),0)
    def test_zero(self):
        self.assertAlmostEqual(upper_logp([(1,0,5)]*9),-9*log(6))
        self.assertAlmostEqual(upper_logp([(1,0,5)]*1000),-1000*log(6))
        bound = separated_lower(9)
        self.assertAlmostEqual((bound/(bound+5))**9,0.05)
    def test_invalid(self):
        with self.assertRaises(ValueError):
            upper_logp([(0,6,5)])

if __name__=='__main__':
    unittest.main()
