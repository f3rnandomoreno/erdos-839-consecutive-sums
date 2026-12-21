"""Reproducible, finite adversarial tests of uniform.tex. Python 3, no dependencies."""
from collections import Counter, defaultdict
from itertools import combinations, product
from math import log


def codes():
    for m in range(2, 129):
        codes = [2*m*m*r + r*r for r in range(m)]
        assert max(codes) < 4*m**3
        assert len({a-b for a in codes for b in codes if a != b}) == m*(m-1)
    m = 18
    scale = 32*m**3
    raw = list(range(1,11)) + [12,13]
    count = hits = raw_bad = 0
    for labels in product(range(2), repeat=len(raw)):
        e = []
        padded = (2,) + labels + (2,)
        for i in range(len(raw)+1):
            r = 9*(i % 2) + 3*padded[i] + padded[i+1]
            e.append(2*m*m*r+r*r)
        encoded = [scale*b+e[i+1]-e[i] for i,b in enumerate(raw)]
        assert encoded[0] > 0 and encoded == sorted(set(encoded))
        for j,k,v in combinations(range(len(raw)),3):
            count += 1
            matches = labels[j] == labels[k] == labels[v]
            raw_hit = sum(raw[j:k+1]) == raw[v]
            raw_bad += int(raw_hit and not matches)
            if sum(encoded[j:k+1]) == encoded[v]:
                hits += 1
                assert raw_hit and matches
    assert hits and raw_bad
    print(f"Codes, m=2..128. {count} label/triple tests, {hits} encoded hits. "
          f"Without coding, {raw_bad} hits have mismatched labels.")


def packets():
    # T=9 only tests the packet and rank geometry. No random U is claimed here.
    p, T = 3, 9
    P, Q, V = T**4, T**3, T//p
    L, c = 2*Q+1, 2*Q//p
    step = L+V-1
    a0 = (V-1)//2
    g = lambda x: p*x+1
    assert (c, a0, step//V) == (486, 1, 487)
    for a in range(-P,P):
        good = (g(a+c)-L*g(a+Q)) % P == 0
        assert good == (a % V == a0)
    for s in range(P):
        gaps = reps = 0
        for a in range(a0,step,V):
            offset = (s-a) % step
            gaps += int(offset >= L)
            reps += int(offset == c)
        assert gaps <= 1 and reps <= 1
    rows = []
    prefix = [0]
    for block, phase in zip([0,1,3,5,6,9],[0,0,1,1,13,71]):
        base = block*P
        start = base + (a0 + phase*V) % step
        assert start+L <= base+P
        row = {}
        for s in range(base,base+P):
            if start <= s < start+L and s != start+Q:
                continue
            ell, rep = (L,start+c) if s == start+Q else (1,s)
            row[s % P] = (len(prefix),s,ell)
            prefix.append(prefix[-1]+g(rep))
        assert len(row) == P-2*Q
        rows.append(row)
    w = P-2*Q
    checks = long_pairs = control = 0
    for i,j in combinations(range(len(rows)),2):
        for s in rows[i].keys() & rows[j].keys():
            r,x,left = rows[i][s]
            v,y,right = rows[j][s]
            k = v-r+1
            q = (k-1)//w
            assert j-i in (q,q+1)
            assert (r-1+k-1) % w == (v-1) % w
            assert k % Q == 1
            a,b = x-left//2,y+right//2
            total = (b-a+1)*(g(a)+g(b))//2
            assert (prefix[v]-prefix[r-1]-total) % P == 0
            checks += 1
            if left == right == L:
                long_pairs += 1
                control += int((prefix[v]-prefix[r-1]+p-total) % P != 0)
    assert long_pairs == control and control
    print(f"Packets. {P*(step//V)} site/layout pairs, {checks} matching-centre "
          f"strings, including {long_pairs} long/long. Moving one long representative "
          f"one place breaks the congruence in {control} of {long_pairs} controls.")


def ranks(p,d,forced):
    # Aggregate offsets which have a common rank-minus-offset, for all choices of U.
    T = p**(d//4)
    P,Q,V = T**4,T**3,T//p
    L,step,c = 2*Q+1,2*Q+V,2*Q//p
    starts = list(range((V-1)//2,P-L+1,step))
    N = len(starts)
    mandatory = {1+((N-3)*j)//forced for j in range(forced)}
    assert len(mandatory) == forced <= T//100
    for j in mandatory:
        forbidden = starts[j]+Q
        assert L < forbidden < P-1-L and forbidden != starts[j]+c
    n = N-forced
    n1,n2 = n//2,n-n//2
    h = T//8-forced
    w = P-2*Q*(T//8)
    choices = list(range((T+31)//32,T//16+1))
    assert choices
    # prior[u] counts earlier compressed candidates, including compulsory ones.
    prior = [0]*len(choices)
    optional = used = total_mass = 0
    lens = Counter()
    cursor = 0
    worst = 0
    def tally(length,shifts):
        # rank = offset + 1 - Q*shift, or absent when shift is None.
        if not length:
            return 0
        atoms = Counter(shifts)
        atoms.pop(None,None)
        # Fix the starting block to the smallest U and use independent U in the next.
        if shifts[0] is not None:
            for dest,weight in atoms.items():
                k = w+1+(shifts[0]-dest)*Q
                assert k >= 2 and k % Q == 1
                lens[k] += length*weight
        return length*max(atoms.values(),default=0)
    for idx,a in enumerate(starts):
        assert (p*(a+c)+1 - L*(p*(a+Q)+1)) % P == 0
        assert a >= cursor
        total_mass += tally(a-cursor,[2*z for z in prior])
        selected = []
        if idx in mandatory:
            used += 1
            selected = [True]*len(choices)
        else:
            # Compare the floor formula with an independent residue test for increments.
            atoms = Counter()
            for t,U in enumerate(choices):
                j,v,size,init = ((optional,U,n1,0) if optional < n1
                                  else (optional-n1,h-U,n2,U))
                assert 0 <= v <= size
                inc = ((j+1)*v) % size < v
                assert prior[t]-used == init + j*v//size
                selected.append(inc)
                atoms[prior[t]-used] += 1
            worst = max(worst,(1+min(optional,n-optional))*max(atoms.values()))
            optional += 1
        total_mass += tally(L-1,[None if flag else 2*z for z,flag in zip(prior,selected)])
        total_mass += tally(1,[2*z+flag for z,flag in zip(prior,selected)])
        prior = [z+flag for z,flag in zip(prior,selected)]
        cursor = a+L
    total_mass += tally(P-cursor,[2*z for z in prior])
    assert all(P-2*Q*z == w for z in prior)
    assert optional == n and used == forced
    assert max(lens.values()) <= total_mass
    assert total_mass < w*len(choices) # a copied U would give w hits at k=w+1
    print(f"p={p}, d={d}, T={T}, b={forced}, |U|={len(choices)}, w={w}. "
          f"max scaled atom = {worst}/{len(choices)}. "
          f"max conditional hits {max(lens.values())}/{len(choices)} "
          f"<= rank mass {total_mass}/{len(choices)} "
          f"({total_mass/(len(choices)*Q*log(P)):.5f} Q log P) < {w} correlated hits.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are active")
    codes()
    packets()
    for params in [(3,16,0),(9,8,0),(3,32,0),(3,32,65),(9,16,65),(81,8,65)]:
        ranks(*params)
