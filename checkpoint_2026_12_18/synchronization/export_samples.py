"""Rebuild the display samples. The output path is explicit and must be new."""
import sys
from check_local import measure, np

if __name__=='__main__':
    samples = measure(800,20,delays=(.0001,.001,.01,.05))
    with open(sys.argv[1],'x') as f:
        np.savetxt(f,samples,delimiter=',',comments='',fmt='%.12g',
                   header='z,quiet,aligned,shift_0001,shift_001,shift_01,shift_05')
