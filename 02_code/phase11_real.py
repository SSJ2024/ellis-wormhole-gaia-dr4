"""Use unchanged Phase10 real fitting and acquisition ingestion with Phase11 paths."""
import phase10_real as R
from dev_fit import ROOT
R.D=ROOT/'01_data/phase11'
R.V=ROOT/'03_validation/phase11/real'
if __name__=='__main__':R.main()
