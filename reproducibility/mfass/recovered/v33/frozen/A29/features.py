"""V33 A. Features of one *supplied*, paired observation. No identifier input."""
import math
import prior

SIDE_OFFSETS = {"acceptor": tuple(range(-20, 3)), "donor": tuple(range(-3, 6))}
DIRECT = {"acceptor": (-3, -2, -1, 0, 1), "donor": tuple(range(-3, 6))}
WORD_START = (0, 0, 4, 20, 84)
NWORDS = 340


def checked(wt, obs, p, left, right):
    if len(wt) != len(obs) or not (0 <= p < len(wt) and 0 <= left < right <= len(wt)):
        raise ValueError("bad length or coordinate")
    if wt[p] == obs[p] or wt[:p] != obs[:p] or wt[p+1:] != obs[p+1:]:
        raise ValueError("expected one paired change at pos")
    return (wt, obs, p, left, right)


def baseline(row):
    w, o, p, left, right = row
    a, d = p - left, p - right
    within = a >= 0 and d < 0
    b0, b1 = prior.base(w, p), prior.base(o, p)
    same = (b0 in prior.PURINE) == (b1 in prior.PURINE)
    x = {
        "P00": prior.score(*row),
        "length": right - left, "inside": int(within),
        "from_left": max(-45, min(a, 12)), "from_right": max(-12, min(d, 12)),
        "abs_left": min(45, abs(a)), "abs_right": min(14, abs(d)),
        "min_distance": min(abs(a), abs(d)), "transition": int(same),
        "purine_diff": int(b1 in prior.PURINE) - int(b0 in prior.PURINE),
        "gc_diff": int(b1 in (1, 2)) - int(b0 in (1, 2)),
    }
    for b in range(4):
        x[f"w{b}"] = int(b0 == b)
        x[f"o{b}"] = int(b1 == b)
    quality, changes, anchors = [], [], []
    for side, function, position, limit in (
        ("acceptor", prior.acceptor, left, prior.A_MAX),
        ("donor", prior.donor, right, prior.D_MAX)
    ):
        before = function(w, position)
        after = function(o, position)
        strength, rem = before[1]/limit, after[1]/limit
        change = prior.native_change(before, after, limit)
        quality.append(strength)
        changes.append(change)
        anchors.append(before[0] - after[0])
        x[side + "_core"] = before[0]
        x[side + "_retained"] = after[0]
        x[side + "_coreloss"] = anchors[-1]
        x[side + "_before"] = strength
        x[side + "_after"] = rem
        x[side + "_loss"] = strength - rem
        x[side + "_Pchange"] = change
        x[side + "_direct"] = int(p-position in DIRECT[side])
    x["weaker"] = min(quality)
    x["max_native_loss"] = max(changes)
    x["max_core_loss"] = max(anchors)
    x["K"] = prior.competition(w, o, p, left, right, *quality)
    x["branch_w"] = prior.branch_support(w, left)
    x["branch_o"] = prior.branch_support(o, left)
    x["branch_loss"] = x["branch_w"] - x["branch_o"]
    x["exon_w"] = prior.exon_support(w, p, left, right) if within else 0.0
    x["exon_o"] = prior.exon_support(o, p, left, right) if within else 0.0
    x["exon_loss"] = x["exon_w"] - x["exon_o"]
    x["cluster_gain"] = prior.exon_cluster(o,p,left,right)-prior.exon_cluster(w,p,left,right)
    return x


def site_value(s, boundary, table, side):
    """Marginal enrichment plus a shrinkage estimate of pair dependence."""
    symbols = [prior.base(s, boundary+i) for i in SIDE_OFFSETS[side]]
    m = table["marginal"]
    marginal = sum(m[j][b] for j,b in enumerate(symbols))
    dep = sum(v[symbols[j]*5+symbols[k]] for j,k,v in table["pairs"])
    return marginal, dep, marginal + dep


def strength_change(x, row, tables, side):
    w,o,p,left,right = row
    ac = side == "acceptor"
    boundary = left if ac else right
    table = tables[side]
    before = site_value(w,boundary,table,side)
    after = site_value(o,boundary,table,side)
    for j,kind in enumerate(("pwm","dependency","total")):
        key = side+"_"+kind
        x[key+"_w"] = before[j]
        x[key+"_o"] = after[j]
        x[key+"_loss"] = before[j] - after[j]
    # Only observed alternatives with a visible anchor and an affected window.
    # Output aggregate changes. No alternative string or coordinate is returned.
    highest_gain = best_new = relative = 0.
    new_nearby = new_internal = 0
    nearest = 100
    for off in SIDE_OFFSETS[side]:
        b = p-off
        if b == boundary or (ac and not 2 <= b < right) or (not ac and not left < b < len(o)-1):
            continue
        if ac:
            gain_core = o[b-2:b].upper()=="AG" and w[b-2:b].upper()!="AG"
            if o[b-2:b].upper() != "AG":
                continue
            old_core = w[b-2:b].upper()=="AG"
        else:
            gain_core = o[b:b+2].upper()=="GT" and w[b:b+2].upper()!="GT"
            if o[b:b+2].upper() not in ("GT","GC"):
                continue
            old_core = w[b:b+2].upper() in ("GT","GC")
        v = site_value(o,b,table,side)[2]
        u = site_value(w,b,table,side)[2] if old_core else -100.0
        if v <= u:
            continue
        distance = abs(b-boundary)
        # Smooth positive change in the strength relative to the natural site.
        def occupancy(z):
            return 1.0/(1.0+2.0**max(-60.0,min(60.0, after[2]-z)))
        inc = occupancy(v) - occupancy(u)
        highest_gain = max(highest_gain, inc)
        relative = max(relative, inc * 25.0/(25.0+distance))
        if gain_core:
            nearest = min(nearest,distance)
            best_new = max(best_new, occupancy(v))
            new_nearby |= int(distance <= 23)
            new_internal |= int(left <= b <= right)
    for kind, val in (("comp_gain",highest_gain),("comp_local",relative),
                      ("new_support",best_new),("new_distance",nearest),
                      ("near_gain",new_nearby),("internal_gain",new_internal)):
        x[side+"_"+kind] = val


def mechanism_features(row, tables):
    w,o,p,left,right = row
    x = {}
    for side in SIDE_OFFSETS:
        strength_change(x,row,tables,side)
    x["strongest_loss"] = max(x["acceptor_total_loss"],x["donor_total_loss"])
    x["largest_local_comp"] = max(x["acceptor_comp_local"],x["donor_comp_local"])
    x["ag_in_tract"] = int(left-24 <= p <= left-3 and x["acceptor_near_gain"])
    for lo, hi in ((4,12),(4,23),(13,30)):
        key = f"tract_{lo}_{hi}"
        def tract(s):
            return sum(prior.base(s, left-j) in prior.PYRIMIDINE for j in range(lo,hi+1))
        x[key] = tract(o)
        x[key+"_loss"] = tract(w)-tract(o)
    start, end = max(0,left-42),max(0,left-15)
    for tag,s in (("w",w),("o",o)):
        x["branch_count_"+tag] = sum(
            prior.base(s,j)==prior.A and prior.base(s,j-2)==prior.T
            for j in range(start,end))
    x["branch_count_loss"] = x["branch_count_w"]-x["branch_count_o"]
    x["branch_A_loss"] = int(15 <= left-p <= 42 and prior.base(w,p)==prior.A)
    return x


def region(row):
    _,_,p,left,right=row
    return "up" if p<left else ("exon" if p<right else "down")


def direct(row):
    _,_,p,left,right=row
    return p-left in DIRECT["acceptor"] or p-right in DIRECT["donor"]


def word_index(s, start, n):
    """Base-four index of an observed window. Do not impute missing bases."""
    v = 0
    for j in range(start, start+n):
        b=prior.base(s,j)
        if b>=4:
            return None
        v=4*v+b
    return v


def affected(row):
    w,o,p,left,right = row
    lo,hi = (0,left) if p<left else ((left,right) if p<right else (right,len(w)))
    result=[]
    for n in range(1,7):
        for j in range(max(lo,p-n+1),min(p,hi-n)+1):
            a,b=word_index(w,j,n),word_index(o,j,n)
            if a is not None and b is not None:
                result.append((n,a,b))
    return result


def lexical_features(row, terms, ridge, enrichment):
    coef=ridge[region(row)]
    z=[0.]*7
    e=[0.]*7
    for n,a,b in terms:
        if n<=4 and not direct(row):
            offset=WORD_START[n]
            z[n]+=coef[offset+b]-coef[offset+a]
        if n>=3:
            table=enrichment[str(n)]
            e[n]+=(table[a]-table[b])/n
    x={"ridge_sum":sum(z),"ridge_short":z[1]+z[2],"ridge_long":z[3]+z[4],
       "enrich_sum":sum(e)/4,
       "enrich_contrast":sum(e)/4*(1 if region(row)=="exon" else -1)}
    for k in range(1,5):
        x[f"ridge_{k}"]=z[k]
        x[f"enrich_{k+2}"]=e[k+2]
    return x
