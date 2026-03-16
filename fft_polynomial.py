#!/usr/bin/env python3
"""FFT polynomial multiplication using complex arithmetic."""
import cmath, math

def fft(a, invert=False):
    n = len(a); j = 0
    for i in range(1, n):
        bit = n >> 1
        while j & bit: j ^= bit; bit >>= 1
        j ^= bit
        if i < j: a[i], a[j] = a[j], a[i]
    length = 2
    while length <= n:
        angle = 2*cmath.pi/length * (-1 if invert else 1)
        wlen = cmath.exp(1j*angle)
        for i in range(0, n, length):
            w = 1
            for k in range(length//2):
                u = a[i+k]; v = a[i+k+length//2]*w
                a[i+k] = u+v; a[i+k+length//2] = u-v
                w *= wlen
        length <<= 1
    if invert:
        for i in range(n): a[i] /= n

def poly_mul(a, b):
    result_len = len(a)+len(b)-1; n = 1
    while n < result_len: n <<= 1
    fa = [complex(x) for x in a]+[0]*(n-len(a))
    fb = [complex(x) for x in b]+[0]*(n-len(b))
    fft(fa); fft(fb)
    fc = [fa[i]*fb[i] for i in range(n)]
    fft(fc, True)
    return [round(x.real) for x in fc[:result_len]]

def main():
    print(f"[1,2,3]*[4,5] = {poly_mul([1,2,3],[4,5])}")

if __name__ == "__main__": main()
