"""Small exact models for ambiguity of translated line patterns."""
from fractions import Fraction as Q
from itertools import combinations
from math import ceil, floor


def number(value):
    """Parse exact inputs. In particular do not silently accept binary floats."""
    if type(value) not in (int, str, Q):
        raise ValueError("use integers, rational strings or Fraction")
    try:
        x = Q(value)
    except (ValueError, ZeroDivisionError) as err:
        raise ValueError("invalid rational input") from err
    return x


def _pattern(spec):
    lines = {}
    for pos, mass in spec["lines"]:
        pos, mass = number(pos), number(mass)
        if pos.denominator != 1 or mass <= 0 or pos in lines:
            raise ValueError("offsets must be distinct integers and masses positive")
        lines[int(pos)] = mass
    lo, hi = map(number, spec["shifts"])
    if lo > hi or sum(lines.values()) != 1:
        raise ValueError("shifts must be ordered and line masses must total one")
    return lines, lo, hi


def _signal(components, model):
    weights, signal = {"A": Q(0), "B": Q(0)}, {}
    for name, shift, mass in components:
        if name not in weights:
            raise ValueError("unknown label")
        lines, lo, hi = model[name]
        shift, mass = number(shift), number(mass)
        if not lo <= shift <= hi or mass <= 0:
            raise ValueError("shift or weight outside model")
        weights[name] += mass
        for pos, weight in lines.items():
            signal[pos + shift] = signal.get(pos + shift, Q(0)) + weight * mass
    if sum(weights.values()) != 1:
        raise ValueError("recipe weights must sum to one")
    return weights, signal


def verify(record):
    """Check a positive witness without invoking the search or assuming optimality."""
    if record.get("format") != "crystalform-witness-1":
        raise ValueError("unknown witness version")
    model = {k: _pattern(record["model"][k]) for k in ("A", "B")}
    mix, left = _signal(record["mixture"], model)
    pure, right = _signal(record["rival"], model)
    k = record["hidden"]
    share = number(record["share"])
    if k not in pure or pure[k] or share != mix[k] or not 0 < share <= Q(1,2):
        raise ValueError("wrong hidden component or share")
    if left != right:
        raise ValueError("different line measures")
    return [[str(k), str(v)] for k, v in sorted(left.items())]


def _vertex(cols, indices):
    # Solve the overdetermined system on a candidate independent support.
    rows = [list(row) + [Q(i == 0)] for i, row in
            enumerate(zip(*(cols[j] for j in indices)))]
    for j in range(len(indices)):
        r = next((r for r in range(j, len(rows)) if rows[r][j]), None)
        if r is None:
            return None
        rows[j], rows[r] = rows[r], rows[j]
        div = rows[j][j]
        rows[j] = [v/div for v in rows[j]]
        for i, row in enumerate(rows):
            if i != j and row[j]:
                rows[i] = [x-row[j]*y for x,y in zip(row,rows[j])]
    if any(row[-1] for row in rows[len(indices):]):
        return None
    values = [row[-1] for row in rows[:len(indices)]]
    return values if min(values) > 0 else None


class Limit(Exception):
    """Search exceeded the small-instance budget."""


def _best(first, second, budget):
    a, l, u = first
    b, g, h = second
    g = max(g, l+min(a)-min(b))
    h = min(h, u+max(a)-max(b))
    if g > h:
        return None
    cuts = sorted({Q(0), Q(1), l%1, u%1, g%1, h%1})
    winner = None
    seen = set()
    for r in cuts[:-1] + [(x+y)/2 for x,y in zip(cuts,cuts[1:])]:
        xr = range(ceil(l-r), floor(u-r)+1)
        yr = range(ceil(g-r), floor(h-r)+1)
        if not xr or not yr or (xr,yr) in seen:
            continue
        seen.add((xr,yr))
        if xr.stop-xr.start + 2*(yr.stop-yr.start) > 18:
            raise Limit
        tags = [(0,x) for x in xr] + [(sign,y) for sign in (1,-1) for y in yr]
        points = sorted({x+i for sign,x in tags for i in (a if sign==0 else b)})
        cols = [[Q(sign==0)] + [(a if sign==0 else b).get(z-x,Q(0)) *
                 (1 if sign==0 else -sign) for z in points] for sign,x in tags]
        for size in range(2, min(len(tags),len(points)+1)+1):
            for idx in combinations(range(len(tags)),size):
                budget[0] -= 1
                if budget[0] < 0:
                    raise Limit
                if idx[0] >= len(xr) or idx[-1] < len(xr):
                    continue
                if len({tags[j][1] for j in idx if tags[j][0]}) != sum(bool(tags[j][0]) for j in idx):
                    continue
                values = _vertex(cols, idx)
                if not values:
                    continue
                terms = [(tags[j][0],tags[j][1]+r,v) for j,v in zip(idx,values)]
                cost = sum(v for sign,x,v in terms if sign==1)
                if winner is None or cost < winner[0]:
                    winner = cost, terms
                if cost == 1:
                    return winner
    return winner


def analyze(model, share="1/2"):
    """Test each direction at an exact positive share no larger than one half."""
    p = number(share)
    if not 0 < p <= Q(1,2):
        raise ValueError("expected 0 < share <= 1/2")
    parsed = {k:_pattern(model[k]) for k in ("A","B")}
    canonical = {k:{"lines":[[x,str(w)] for x,w in sorted(a.items())],
                    "shifts":[str(l),str(u)]} for k,(a,l,u) in parsed.items()}
    out = {}
    for hid,other in (("A","B"),("B","A")):
        try:
            if any(len(a)>8 for a,l,u in parsed.values()):
                raise Limit
            best = _best(parsed[hid],parsed[other],[30000])
        except Limit:
            out[hid] = {"status":"unknown","reason":"search limit"}
            continue
        cap = min(Q(1,2),1/best[0]) if best else Q(0)
        out[hid] = {"status":"no_exact_match","max_share":str(cap)}
        if p > cap:
            continue
        cost, terms = best
        mix, rival = [], []
        for sign,x,v in terms:
            (rival if sign==1 else mix).append([other if sign else hid,str(x),str(p*v)])
        if p*cost < 1:
            for recipe in (mix,rival):
                recipe.append([other,str(parsed[other][1]),str(1-p*cost)])
        proof = dict(format="crystalform-witness-1",model=canonical,hidden=hid,
                     share=str(p),mixture=mix,rival=rival)
        out[hid].update(status="exact_match",witness=proof,lines=verify(proof))
    return out
