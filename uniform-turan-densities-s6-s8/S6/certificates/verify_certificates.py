#!/usr/bin/env python3
"""Finite exact proof checker for S6 low-coordinate trees and high 2D tree.

The certificate generator is NEVER called.  Every tree byte is decoded and its
mathematical leaf inequality recomputed with fractions.Fraction.
Run: python3 -I -S verify_certificates.py
"""
import hashlib,json,sys,time
from pathlib import Path
from fractions import Fraction as Q
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
from s6_exact import box_cert,split_box
from s6_high import test_rect

def verify_low(which):
    src=ROOT/f's6_low_{which}.cert'
    data=src.read_bytes()
    l=[Q(0)]*6;h=[Q(1)]*6;h[which]=Q(3,5)
    stack=[(tuple(l),tuple(h),0)]
    counts=[0,0,0,0];depth=0;min_margin=None
    if not data:raise AssertionError('empty low certificate')
    for j,byte in enumerate(data):
        if not stack:raise AssertionError('unused certificate bytes')
        lo,hi,d=stack.pop();depth=max(depth,d)
        if byte<4:
            kind,margin=box_cert(lo,hi)
            if kind!=byte:raise AssertionError(f'bad leaf type {j}: got {byte} expected {kind}, bounds {(lo,hi)}')
            if margin is None or margin<0:raise AssertionError(f'negative margin at leaf {j}')
            counts[byte]+=1
            if byte in (2,3):min_margin=margin if min_margin is None else min(min_margin,margin)
        elif 4<=byte<=9:
            axis=byte-4
            down,up=split_box(lo,hi,axis)
            if down[0][axis]>=down[1][axis]:raise AssertionError('degenerate split')
            stack.extend([(*up,d+1),(*down,d+1)])
        else:raise AssertionError('invalid byte')
    if stack:raise AssertionError('tree missing children')
    expected=json.loads((ROOT/f's6_low_{which}.json').read_text())
    assert expected['nodes']==len(data)
    assert expected['leaves']==counts
    return {'case':which,'nodes':len(data),'leaf_counts':counts,'max_depth':depth,'minimum_nontrivial_margin':str(min_margin),'sha256':hashlib.sha256(data).hexdigest()}

def verify_high():
    data=(ROOT/'s6_high.cert').read_bytes()
    l=Q(1,70);h=Q(2,5)
    stack=[(l,h,l,h,0)];counts=[0,0];maxdepth=0;minimum=None
    for j,b in enumerate(data):
        if not stack:raise AssertionError('unused high bytes')
        u0,u1,v0,v1,d=stack.pop();maxdepth=max(maxdepth,d)
        if b in (0,1):
            kind,margin,_,_=test_rect(u0,u1,v0,v1)
            if kind!=b:raise AssertionError(f'Invalid high leaf {j}: {b} vs {kind}')
            if margin<0:raise AssertionError('negative high margin')
            counts[b]+=1
            if b==1:minimum=margin if minimum is None else min(minimum,margin)
        elif b==2:
            m=(u0+u1)/2
            stack.extend([(m,u1,v0,v1,d+1),(u0,m,v0,v1,d+1)])
        elif b==3:
            m=(v0+v1)/2
            stack.extend([(u0,u1,m,v1,d+1),(u0,u1,v0,m,d+1)])
        else:raise AssertionError('bad high certificate byte')
    if stack:raise AssertionError('high tree incomplete')
    expected=json.loads((ROOT/'s6_high.json').read_text())
    assert expected['nodes']==len(data)
    assert expected['leaf_counts']==counts
    return {'nodes':len(data),'leaf_counts':counts,'max_depth':maxdepth,'minimum_interval_margin':str(minimum),'sha256':hashlib.sha256(data).hexdigest()}

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Do not run under python -O')
    t=time.monotonic()
    print('HIGH',verify_high(),flush=True)
    for i in [0,1,2]:print('LOW',verify_low(i),flush=True)
    print(f'S6 ALL EXACT SUBDIVISION CERTIFICATES VERIFIED, elapsed {time.monotonic()-t:.2f}s',flush=True)
