"""Ensayos pequeños para las reglas de clasificación y los mínimos exactos."""
import importlib
import numpy as np
import unittest

calc = importlib.import_module('35_respuestas_locales')

class Test35(unittest.TestCase):
    def label(self,seq):
        return {k:v[0] for k,v in calc.describe(np.array(seq,dtype=float)[:,None]).items()}
    def test_rising_cross_diverging(self):
        z=self.label([-1,-.7,-.4,1.5])
        self.assertEqual((z['candidato'],z['balance'],z['cruce']),('Restauración','Diverge','Ascendente'))
        self.assertEqual(z['recuperacion_desde_deficit'],0)
    def test_falling_cross_approach(self):
        z=self.label([4,2,.5,-1])
        self.assertEqual((z['candidato'],z['balance'],z['cruce']),('Degradación','Converge','Descendente'))
        self.assertEqual(z['acercamiento_continuo'],0)
    def test_rise_below_reference(self):
        z=self.label([-3,-2,-2,-.1])
        self.assertEqual((z['candidato'],z['recuperacion_desde_deficit'],z['cruce']),('Sin asignar',1,'Sin cruce'))
    def test_increase_above(self):
        z=self.label([1,2,3,4])
        self.assertEqual((z['balance'],z['cruce']),('Diverge','Sin cruce'))
    def test_zero_endpoint(self):
        z=self.label([3,2,1,0])
        self.assertEqual((z['acercamiento_continuo'],z['cruce']),(1,'Sin cruce'))
    def test_equal_distance(self):
        z=self.label([-1,0,.1,1])
        self.assertEqual(z['balance'],'Empate')
    def test_flat_and_reversal(self):
        for x in [[1,1,1,1],[1,3,2,4]]:
            self.assertEqual(self.label(x)['direccion'],'Sin orden')
    def test_exact(self):
        for codes,den in [([0,1,2,3],24),([0,1,2,2,3],60)]:
            y=np.arange(len(codes))[:,None]
            p,q=calc.exact(y,np.array(codes),np.array([True]))
            self.assertAlmostEqual(p[0],2/den)
            self.assertAlmostEqual(p[0],q[0])
    def test_changed_cross(self):
        a=np.array([-3,-2,-1,.1])[:,None]
        b=np.array([-3,-2,-1,-.1])[:,None]
        self.assertFalse(calc.agrees(a,b)[0])
if __name__=='__main__':
    unittest.main()
