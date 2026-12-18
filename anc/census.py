"""Finite-time margin observations in a real-coordinate rotation chart."""

import argparse
import os
from pathlib import Path
import tempfile
import numpy as np


def measure(epsilon, count, steps, gpu=None):
    rng = np.random.default_rng(731014)
    x = rng.random(count)-.5
    y = rng.random(count)
    distance = .5-abs(x)
    c = np.cos(epsilon)
    if gpu is not None:
        distance = gpu(x,y,c,steps)
    else:
        for _ in range(steps):
            previous = x
            x = (c*previous+y+.5) % 1-.5
            y = (y-(1-c)*(previous+x)) % 1
            np.minimum(distance,.5-abs(x),out=distance)
    minimum = distance/np.tan(epsilon/2)
    bins = [np.mean(minimum > tol) for tol in (.1,.03,.01,.003,.001,.0003,.0001,.00001,.000001)]
    print(f'{epsilon:.8f}, N={count}, steps={steps}: '+', '.join(f'{100*p:.3f}' for p in bins),flush=True)


def device_runner():
    os.environ['CUPY_CACHE_IN_MEMORY'] = '1'
    tempfile.tempdir = str(Path(__file__).resolve().parent)
    import cupy as cp

    kernel = cp.RawKernel(r'''
    extern "C" __global__ void margin(const double* x0, const double* y0,
            double* out, int count, int steps, double c) {
        int i = blockDim.x * blockIdx.x + threadIdx.x;
        if (i >= count) return;
        double x = x0[i], y = y0[i];
        double nearest = .5 - fabs(x);
        for (int t = 0; t < steps; ++t) {
            double previous = x;
            double u = c * previous + y;
            x = u - floor(u + .5);
            y = y - (1-c) * (previous+x);
            y = y - floor(y);
            nearest = fmin(nearest, .5 - fabs(x));
        }
        out[i] = nearest;
    }''','margin',options=('--fmad=false',))

    def run(x,y,c,steps):
        out = cp.empty(x.size,dtype=np.float64)
        kernel(((x.size+255)//256,),(256,),
               (cp.asarray(x),cp.asarray(y),out,np.int32(x.size),np.int32(steps),np.float64(c)))
        return cp.asnumpy(out)

    return run


if __name__ == '__main__':
    cli = argparse.ArgumentParser()
    cli.add_argument('--count',type=int,default=4096)
    cli.add_argument('--steps',type=int,default=20000)
    cli.add_argument('--gpu',action='store_true')
    args = cli.parse_args()
    gpu = device_runner() if args.gpu else None
    for epsilon in (.05,.1,np.arccos(.75)):
        measure(epsilon,args.count,args.steps,gpu)
