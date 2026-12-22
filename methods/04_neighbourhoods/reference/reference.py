"""Small reference implementation. No name, annotation or case/control field enters enumeration."""
from itertools import combinations
from math import exp, log, log1p, inf

def canonical(rows):
    """rows = (raw rank offset, absolute strand +/-, family) including the center. Use only with genomic offsets."""
    rows = list(rows)
    centers = [s for i,s,f in rows if i==0]
    if len(centers)!=1 or centers[0] not in ('+','-'):
        raise ValueError('one center with valid strand required')
    ref = centers[0]
    out = {}
    for i,s,f in rows:
        if i==0:
            continue
        if s not in ('+','-') or not f or abs(i)>10 or not isinstance(i,int):
            raise ValueError('missing or invalid ordinal, strand or family')
        j = i if ref=='+' else -i
        if j in out:
            raise ValueError('duplicate position')
        out[j] = (f, int(s==ref))
    return out

def signatures(pos):
    """pos[relative_ORF] = (full anonymous family id, 0/1 same_strand); center implicitly at 0. Only fully assigned windows here."""
    if set(pos) != set(range(-10,0))|set(range(1,11)):
        raise ValueError('use separate visibility masks for partial windows')
    if any(not f or s not in (0,1) for f,s in pos.values()):
        raise ValueError('unresolved family or strand')
    def key(indices):
        return tuple((i,*pos[i]) for i in indices if i)
    # 20 pair positions; 190 unordered choices of two distinct signed positions.
    for i in sorted(pos):
        yield ('pair_pos',key([i]))
    for i,j in combinations(sorted(pos),2):
        yield ('two_pos',key([i,j]))
    # 115 intervals with >=3 neighbors, spanning zero. No duplicate tests for the smallest intervals.
    for left in range(11):
        for right in range(11):
            if left+right>=3:
                yield ('block',key(range(-left,right+1)))

def logadd(x,y):
    if x<y:
        x,y = y,x
    return x if y==-inf else x+log1p(exp(y-x))

def upper_logp(groups):
    """Natural log of one-sided conditional tail. (target 0/1, positive controls, all controls).
    Exact distribution by log DP under independent exchangeable sets. O(n * observed) for audit only.
    Skip uninformative all-zero and all-positive sets. No continuity correction.
    """
    probs = []
    obs = 0
    for target,ctrl,m in groups:
        if any(not isinstance(j,int) for j in (target,ctrl,m)) or m<1 or target not in (0,1) or not 0<=ctrl<=m:
            raise ValueError('invalid group counts')
        k = target+ctrl
        if k in (0,m+1):
            continue
        probs.append(k/(m+1))
        obs += target
    if obs==0:
        return 0.
    if obs==len(probs):
        return sum(log(p) for p in probs)
    dp = [0.] + [-inf]*obs
    for i,p in enumerate(probs,1):
        lp,lq = log(p),log1p(-p)
        for j in range(min(i,obs),0,-1):
            dp[j] = logadd(dp[j] if j==obs else dp[j]+lq, dp[j-1]+lp)
        dp[0] += lq
    return min(0.,dp[obs])

def separated_lower(hits,m=5,alpha=.05):
    """One-sided 1-alpha lower confidence limit for a common conditional odds ratio.
    Equal m, exactly one positive per informative group, always the target.
    """
    if hits<1 or m<1 or not 0<alpha<1:
        raise ValueError('not an informative separated sample')
    p = exp(log(alpha)/hits)
    return m*p/(1-p)
