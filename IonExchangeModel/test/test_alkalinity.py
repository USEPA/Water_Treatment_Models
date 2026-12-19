# -*- coding: utf-8 -*-

from context import hsdmix
from context import psdmix

import os
import unittest
import warnings

import numpy as np


DATA_DIR = os.path.join(os.path.dirname(__file__), 'data')

# =============================================================
# Reference values at pH in the range from 8.3 to 6.0
# Carbonate alkalinity fraction alpha_1 / (alpha_1 + 2 * alpha_2)
# with pK1 = 6.42, pK2 = 10.43 (15 deg C):
# 100 mg/L CaCO3 (1.99820 meq/L) as meq/L HCO3-
# 2.5 meq/L CaCO3 as meq/L HCO3-
# =============================================================

ref_mg = [1.96901, 1.98091, 1.98798, 1.99217, 1.99465,
          1.99611, 1.99697, 1.99747, 1.99777, 1.99795, 1.99805]

ref_meq = [2.46348, 2.47836, 2.48721, 2.49246, 2.49555,
           2.49738, 2.49846, 2.49909, 2.49946, 2.49968, 2.49981]


class AlkalinityTestSuite(unittest.TestCase):
    """Test Total Alkalinity to Bicarbonate ion conversion."""
    
    def setUp(self):
        warnings.simplefilter('ignore', PendingDeprecationWarning)
        self.infile1 = DATA_DIR+'/alkalinity_test_mg.xlsx'
        self.infile2 = DATA_DIR+'/alkalinity_test_meq.xlsx'

    def test_mg_HSDM(self):
        """ HSDM, Total Alkalinity in mg/L as CaCO3 """
        IEX = hsdmix.HSDMIX(self.infile1)
 
        assert np.allclose(IEX.Cin_t['BICARBONATE'], ref_mg)

    def test_meq_HSDM(self):
        """ HSDM, Total Alkalinity in meq/L as CaCO3 """
        IEX = hsdmix.HSDMIX(self.infile2)
 
        assert np.allclose(IEX.Cin_t['BICARBONATE'], ref_meq)

    def test_mg_PSDM(self):
        """ HSDM, Total Alkalinity in mg/L as CaCO3 """
        IEX = psdmix.PSDMIX(self.infile1)
 
        assert np.allclose(IEX.Cin_t['BICARBONATE'], ref_mg)

    def test_meq_PSDM(self):
        """ HSDM, Total Alkalinity in meq/L as CaCO3 """
        IEX = psdmix.PSDMIX(self.infile2)
 
        assert np.allclose(IEX.Cin_t['BICARBONATE'], ref_meq)
   

if __name__ == '__main__':
    unittest.main()
