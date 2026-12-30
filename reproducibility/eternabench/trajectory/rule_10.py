import math


def zeros(n):
    return [[0.0] * (n + 1) for i in range(n + 1)]


def record_run(diff2, diff3, lo, hi, mass):
    # Unpaired interval with inclusive start and exclusive end.
    if hi - lo >= 2:
        diff2[lo] += mass
        diff2[hi - 1] -= mass
    if hi - lo >= 3:
        diff3[lo] += mass
        diff3[hi - 2] -= mass


def predict(s):
    n = len(s)
    rt = 0.62
    kinds = {
        ('C', 'G'): 0, ('G', 'C'): 1,
        ('G', 'U'): 2, ('U', 'G'): 3,
        ('A', 'U'): 4, ('U', 'A'): 5
    }
    reverse = (1, 0, 3, 2, 5, 4)
    # Approximate stacking stabilization in kcal/mol.
    gain = (
        (2.4, 3.3, 2.1, 1.4, 2.1, 2.1),
        (3.3, 3.4, 2.5, 1.5, 2.2, 2.4),
        (2.1, 2.5, -1.3, 0.5, 1.4, 1.3),
        (1.4, 1.5, 0.5, -0.3, 0.6, 1.0),
        (2.1, 2.2, 1.4, 0.6, 1.1, 0.9),
        (2.1, 2.4, 1.3, 1.0, 0.9, 1.3)
    )
    stack = [[math.exp(row[reverse[u]] / rt) for u in range(6)]
             for row in gain]
    cap = [1.0, 1.0] + [math.exp(-0.5 / rt)] * 4
    outer = [c * math.exp(0.7 / rt) for c in cap]
    branch = [c * math.exp(1.5 / rt) for c in cap]
    close = [c * math.exp(-9.3 / rt) for c in branch]
    bonus = math.exp(1.5 / rt)

    # Transitions to a single enclosed helix.
    jumps = []
    for gap in range(9):
        for x in range(gap + 1):
            y = gap - x
            if gap == 0:
                cost = 0.0
            elif gap == 1:
                cost = 3.8
            elif x == 0 or y == 0:
                cost = 2.8 + 1.1 * math.log(gap / 2)
            else:
                cost = 1.2 + 1.1 * math.log(gap / 2) + 0.55 * abs(x - y)
            jumps.append((x + 1, y + 1, math.exp(-cost / rt)))

    hairpin = [0.0] * (n + 1)
    for r in range(3, n):
        if r == 3:
            cost = 5.5
        elif r == 4:
            cost = 4.8
        elif r == 5:
            cost = 4.9
        else:
            cost = 4.7 + 1.1 * math.log(r / 6)
        hairpin[r] = math.exp(-cost / rt)

    # Closed pairs, intervals with at least one or two branches,
    # and unrestricted exterior suffixes.
    kind = [[-1] * n for i in range(n)]
    helix = zeros(n)
    one = zeros(n)
    two = zeros(n)
    free = [1.0] * (n + 1)
    parts = [[] for i in range(n)]
    for i in range(n - 1, -1, -1):
        free[i] = free[i + 1]
        starts = [0.0] * n
        for j in range(i + 4, n):
            t = kinds.get((s[i], s[j]), -1)
            if t < 0:
                continue
            kind[i][j] = t
            h = hairpin[j - i - 1] * cap[t]
            locked = 0.0
            if j - i == 5:
                gnra = s[i + 1] == 'G' and s[j - 2] in 'AG' and s[j - 1] == 'A'
                uncg = s[i + 1] == 'U' and s[j - 2] == 'C' and s[j - 1] == 'G'
                if gnra or uncg:
                    h *= bonus
                    locked = h
            b = h + close[t] * two[i + 1][j - 1]
            edges = []
            for di, dj, weight in jumps:
                k = i + di
                l = j - dj
                if l - k < 4:
                    break
                u = kind[k][l]
                if u < 0:
                    continue
                if di + dj <= 3:
                    w = weight * stack[t][u]
                else:
                    w = weight * cap[t] * cap[u]
                b += w * helix[k][l]
                edges.append((k, l, w))
            helix[i][j] = b
            parts[i].append((j, t, h, locked, edges))
            free[i] += outer[t] * b * free[j + 1]
            v = branch[t] * b
            starts[j] = v
            for r in range(j + 5, n):
                two[i][r] += v * one[j + 1][r]
        running = 0.0
        for j in range(i + 4, n):
            running += starts[j]
            one[i][j] = one[i + 1][j] + running + two[i][j]
            two[i][j] += two[i + 1][j]

    # Reverse propagation and joint local mobility moments.
    dh = zeros(n)
    d1 = zeros(n)
    d2 = zeros(n)
    df = [0.0] * (n + 1)
    df[0] = 1.0 / free[0]
    paired = [0.0] * n
    same = [0.0] * n
    packed = [0.0] * n
    pinned = [0.0] * n
    extruded = [0.0] * n
    turn_end = [0.0] * n
    joint2 = [0.0] * n
    extend3 = [0.0] * n
    diff2 = [0.0] * (n + 1)
    diff3 = [0.0] * (n + 1)
    for i in range(n):
        df[i + 1] += df[i]
        if i + 2 <= n:
            joint2[i] += df[i] * free[i + 2]
        if i + 3 <= n:
            extend3[i] += df[i] * free[i + 3]
        running = 0.0
        tail = [0.0] * n
        ends = [0.0] * n
        for j in range(n - 1, i + 3, -1):
            joint2[i] += d1[i][j] * one[i + 2][j] + d2[i][j] * two[i + 2][j]
            extend3[i] += d1[i][j] * one[i + 3][j] + d2[i][j] * two[i + 3][j]
            d1[i + 1][j] += d1[i][j]
            d2[i + 1][j] += d2[i][j]
            running += d1[i][j]
            tail[j] = running
        for j, t, h, locked, edges in parts[i]:
            b = helix[i][j]
            m = tail[j]
            v = branch[t] * b
            ends[j] = v
            for r in range(j + 5, n):
                d = d1[i][r] + d2[i][r]
                m += d * one[j + 1][r]
                d1[j + 1][r] += d * v
            df[j + 1] += df[i] * outer[t] * b
            a = dh[i][j] + df[i] * outer[t] * free[j + 1] + m * branch[t]
            p = a * b
            paired[i] += p
            paired[j] += p
            same[i] += p * p
            same[j] += p * p
            pinned[i + 1] += a * locked
            pinned[j - 1] += a * locked
            turn_end[j - 1] += a * (h - 0.75 * locked)
            record_run(diff2, diff3, i + 1, j, a * h)
            if locked > 0.0:
                loss = 0.75 * a * locked
                joint2[i + 1] -= loss
                joint2[j - 2] -= loss
                # Only the first two positions require mobility here.
                extend3[i + 1] -= loss
            d2[i + 1][j - 1] += a * close[t]
            for k, l, w in edges:
                dh[k][l] += a * w
                q = a * w * helix[k][l]
                if k > i + 2:
                    record_run(diff2, diff3, i + 1, k, q)
                if j > l + 2:
                    record_run(diff2, diff3, l + 1, j, q)
                if k == i + 1 and l == j - 1:
                    # Protection from excess stacking over neutral contact.
                    protected = q * max(0.0, 1.0 - 1.0 / w)
                    packed[i] += protected
                    packed[j] += protected
                    packed[k] += protected
                    packed[l] += protected
                elif k == i + 2 and l == j - 1:
                    extruded[i + 1] += q
                elif k == i + 1 and l == j - 2:
                    extruded[j - 1] += q
        # Unpaired suffix after the final multiloop branch.
        running = 0.0
        for r in range(i + 5, n - 1):
            running += ends[r - 1]
            joint2[r] += running * tail[r + 1]
            if r + 2 < n:
                extend3[r] += running * tail[r + 2]

    mobile = [max(0.0, min(1.0, 1.0 - paired[i] - 0.75 * pinned[i]))
              for i in range(n)]
    run2 = 0.0
    run3 = 0.0
    for i in range(n - 1):
        run2 += diff2[i]
        run3 += diff3[i]
        joint2[i] = max(0.0, min(mobile[i], mobile[i + 1], joint2[i] + run2))
        if i + 2 < n:
            extend3[i] = max(0.0, min(joint2[i], extend3[i] + run3))

    answer = []
    for i in range(n):
        left = joint2[i - 1] if i > 0 else mobile[i]
        right = joint2[i] if i + 1 < n else mobile[i]
        # Hairpin closure precludes the free overhang correction.
        if i > 0 and i + 1 < n:
            right += max(0.0, left - extend3[i - 1] - turn_end[i])
        # A single extruded bulge has two exposed flanks.
        left += extruded[i]
        right += extruded[i]
        fray = max(0.0, min(1.0, paired[i] - 0.5 * packed[i]))
        # Distinct partners in two independent ensemble draws.
        exchange = max(0.0, min(paired[i], paired[i] * paired[i] - same[i]))
        if paired[i] > 0.0:
            fray *= 1.0 - exchange / paired[i]
        rate = 1.6 if s[i] in 'AG' else 1.0
        chemical = 0.12 * fray + 0.45 * (mobile[i] + exchange) + 0.16 * (left + right)
        value = 0.05 + rate * chemical
        answer.append(value)
    return answer
