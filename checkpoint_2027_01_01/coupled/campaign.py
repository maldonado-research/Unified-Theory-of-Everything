"""Reproduce the archived integration grid. Standard output is CSV."""
import csv
import sys
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from contextlib import ExitStack
import atexit
from evolve import compile_stream, evolve

# Two additional settings are numerical roots of the previous edition's pressure contrast.
centers=(1.005,1.025,1.07)
zeros=(1.0098339070799895,1.051300610792864)
delays=(.01,.005,.0025,.00125)
stack=ExitStack()
atexit.register(stack.close)


@lru_cache(None)
def library():
    return stack.enter_context(compile_stream())


def grid():
    for x in centers+zeros:
        for d in delays:
            for r in (8,16,24):
                yield x,d,r,12,12,6,6,4,1/4096
    # Change one resolution at a time from the middle run.
    for x in (centers[1],zeros[0]):
        for d in (delays[0],delays[-1]):
            for args in [(18,12,6,6,4,1/4096),(12,20,6,6,4,1/4096),
                         (12,12,9,6,4,1/4096),(12,12,6,6,8,1/4096),
                         (12,12,6,6,4,1/8192),(12,12,6,4,4,1/4096)]:
                yield x,d,16,*args


def refined():
    for x in centers+zeros:
        for d in delays:
            yield x,d,32,16,16,8,6,8,1/8192


def run(args):
    return evolve(library(),*args)


if __name__=='__main__':
    jobs=list(refined() if '--refined' in sys.argv[2:] else grid())
    with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv)>1 else 1) as pool:
        for i,pair in enumerate(pool.map(run,jobs)):
            if i==0:
                writer=csv.DictWriter(sys.stdout,list(pair[0]),lineterminator='\n')
                writer.writeheader()
            writer.writerows(pair)
            sys.stdout.flush()
            print(i+1,'of',len(jobs),file=sys.stderr,flush=True)
