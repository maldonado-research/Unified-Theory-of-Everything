"""Extract six successive passages through the kinetic operator at each detector."""
import csv
import sys
from concurrent.futures import ProcessPoolExecutor

from campaign import library, centers, zeros, delays
from evolve import evolve


def grid():
    for x in (centers[1],*zeros):
        for d in delays:
            for r in (12,20):
                yield x,d,r


def run(args):
    return evolve(library(),*args,ne=12,nm=12,nl=6,order=6,steps=4,terms=6)


if __name__=='__main__':
    jobs=list(grid())
    with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv)>1 else 1) as pool:
        for i,pair in enumerate(pool.map(run,jobs)):
            if i==0:
                writer=csv.DictWriter(sys.stdout,list(pair[0]),lineterminator='\n')
                writer.writeheader()
            writer.writerows(pair)
            sys.stdout.flush()
            print(i+1,'of',len(jobs),file=sys.stderr,flush=True)
