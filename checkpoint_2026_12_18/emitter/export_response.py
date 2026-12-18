"""Write the four normalized curves for the timing demonstration to standard output."""
import sys
import numpy as np
from check_delay_response import setup, b0, norm, minimax

if __name__ == '__main__':
    n = 800
    delayed, rate, _, quiet = setup(n)
    peak = norm(quiet)
    columns = [np.linspace(0,1,n+1),quiet/peak]
    for frac,opt in [(.01,.00081825),(.1,.00822505),(1.,.08452583)]:
        wave = (rate(delayed(frac*b0))-quiet)/peak
        if abs(minimax(quiet/peak,wave)[0]-opt)>1.e-7:
            raise ArithmeticError("Wave response changed. Check the timing study.")
        columns.append(wave)
    np.savetxt(sys.stdout,np.column_stack(columns),delimiter=',',comments='',
               fmt='%.12g',header='time_fraction,quiet,wave_1pct,wave_10pct,wave_100pct')
