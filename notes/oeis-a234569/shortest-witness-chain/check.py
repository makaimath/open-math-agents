import sys
from itertools import combinations

def fastest(s,k):
    a = list(s[:k])
    j = k - 1
    while j + 1 < len(s):
        x, y = a[-2:]
        if s[j + 1] < x + y:
            while j + 1 < len(s) and s[j + 1] < x + y:
                j += 1
            a.append(s[j])
        elif s[j + 1] < s[j - 1] + y:
            a.insert(-1, s[j - 1])
        else:
            break
    return a

def oracle(s,k):
    states={(s[k-2],s[k-1]):k}
    for j in range(k-1,len(s)):
        for (x,y),length in list(states.items()):
            if y!=s[j]: continue
            for z in s[j+1:]:
                if z>=x+y: break
                states[y,z]=min(states.get((y,z),len(s)+1),length+1)
    best=max(y for x,y in states)
    return best,min(n for (x,y),n in states.items() if y==best)

def check(s,k):
    a=fastest(s,k)
    assert a[:k]==list(s[:k]) and all(z<x+y for x,y,z in zip(a[k-2:],a[k-1:],a[k:]))
    assert (a[-1],len(a))==oracle(s,k),(s,k,a,oracle(s,k))
if __name__=='__main__':
    s=[int(l.split()[1]) for l in open(sys.argv[1]) if l.strip() and l[0]!='#']
    for n in range(6,len(s)+1): check(s[:n],6)
    for n in range(2,10):
        for s in combinations(range(2,17),n): check(s,2)
    print('ok')
