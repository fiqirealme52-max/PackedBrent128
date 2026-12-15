import os
import sys
from math import gcd, isqrt

# Tunable constants (chosen by local benchmark; see README).
TD_BOUND = 2000        # trial-division bound
TD_CHUNK = 32          # primes per primorial-gcd chunk
GROUP_K = 8            # residuals packed into one CRT modulus
BATCH = 128            # Brent steps between gcd checks
P1_B1 = 5000           # Pollard p-1 stage bound (0 disables)
P1_TRIGGER_R = 256     # run p-1 once Brent phase length reaches this
P1_MIN_BITS = 48       # only residuals at least this large get stages
GROUP_MODE = "desc"    # residual grouping: "desc", "asc", or "interleave"
PPLUS_B1 = 1000        # Williams p+1 stage bound (0 disables)
PPLUS_TRIGGER_R = 512  # run p+1 once Brent phase length reaches this
STAGE_GROUPS = 4       # only this many leading groups get p-1/p+1 stages

CHUNKS = []            # (chunk product, primes tuple, first prime)
P1_CHUNKS = []         # exponent blocks whose product is lcm(1..P1_B1)
PP_EXPONENT = 1        # lcm(1..PPLUS_B1)


def _build_tables():
    global CHUNKS, P1_CHUNKS, PP_EXPONENT
    bound = max(TD_BOUND, P1_B1, PPLUS_B1)
    sieve = bytearray(b"\x01") * (bound + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(bound) + 1):
        if sieve[i]:
            sieve[i * i::i] = b"\x00" * len(sieve[i * i::i])
    primes = [i for i in range(bound + 1) if sieve[i]]

    td_primes = [p for p in primes if p <= TD_BOUND]
    CHUNKS = []
    for i in range(0, len(td_primes), TD_CHUNK):
        part = td_primes[i:i + TD_CHUNK]
        prod = 1
        for p in part:
            prod *= p
        CHUNKS.append((prod, tuple(part), part[0]))

    P1_CHUNKS = []
    if P1_B1:
        cur = 1
        bits = 0
        for p in primes:
            if p > P1_B1:
                break
            q = p
            while q * p <= P1_B1:
                q *= p
            cur *= q
            bits += q.bit_length()
            if bits >= 1024:
                P1_CHUNKS.append(cur)
                cur = 1
                bits = 0
        if cur > 1:
            P1_CHUNKS.append(cur)

    PP_EXPONENT = 1
    if PPLUS_B1:
        for p in primes:
            if p > PPLUS_B1:
                break
            q = p
            while q * p <= PPLUS_B1:
                q *= p
            PP_EXPONENT *= q


_build_tables()

# Deterministic Miller-Rabin bases.
#   n < 2**32:            (2, 7, 61)
#   n < 2152302898747:    (2, 3, 5, 7, 11)
#   n < 2**64:            the 7-base set below (Sinclair)
_MR_SMALL = (2, 7, 61)
_MR_MID = (2, 3, 5, 7, 11)
_MR_BIG = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 4294967296:
        bases = _MR_SMALL
    elif n < 2152302898747:
        bases = _MR_MID
    else:
        bases = _MR_BIG
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def trial_divide(n, out):
    """Append small prime factors of n to out.

    Returns 0 when n is fully handled (factored, or the residual was
    proven prime by the trial bound and appended), else the residual.
    """
    for prod, primes, first in CHUNKS:
        if first * first > n:
            out.append(n)
            return 0
        if gcd(n, prod) > 1:
            for p in primes:
                if p * p > n:
                    out.append(n)
                    return 0
                while n % p == 0:
                    out.append(p)
                    n //= p
                    if n == 1:
                        return 0
    return n


def _p1_stage(items):
    """Pollard p-1 on a packed modulus. Returns {n: factor} for solved."""
    solved = {}
    remaining = list(items)
    modulus = 1
    for n in remaining:
        modulus *= n
    a = 2
    for exponent in P1_CHUNKS:
        a = pow(a, exponent, modulus)
        g = gcd(a - 1, modulus)
        if g == 1:
            continue
        keep = []
        drop = 1
        for n in remaining:
            gi = gcd(g, n)
            if 1 < gi < n:
                solved[n] = gi
                drop *= n
            elif gi == n:
                # Both factors divide a-1 at this granularity; leave the
                # number to rho, but drop it from the p-1 modulus.
                drop *= n
            else:
                keep.append(n)
        remaining = keep
        if not remaining:
            break
        modulus //= drop
        a %= modulus
        if a == 1:
            break
    return solved


def _jacobi(a, n):
    a %= n
    result = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                result = -result
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            result = -result
        a %= n
    return result if n == 1 else 0


def _pplus_stage(items):
    """Williams p+1 via a Lucas ladder on a packed modulus.

    Picks the Lucas parameter P whose discriminant D = P*P-4 has
    Jacobi(D, n) = -1 for the most components (only then does the
    sequence order divide p+1 for a factor p of n). Returns {n: factor}.
    """
    best_p = 3
    best_score = -1
    for p in range(3, 11):
        d = p * p - 4
        score = 0
        for n in items:
            if _jacobi(d, n) == -1:
                score += 1
        if score > best_score:
            best_score = score
            best_p = p
    modulus = 1
    for n in items:
        modulus *= n
    # Lucas ladder for V_E(P, 1): maintain (V_k, V_{k+1}).
    v = best_p
    w = (best_p * best_p - 2) % modulus
    for bit in bin(PP_EXPONENT)[3:]:
        if bit == "0":
            w = (v * w - best_p) % modulus
            v = (v * v - 2) % modulus
        else:
            v = (v * w - best_p) % modulus
            w = (w * w - 2) % modulus
    g = gcd(v - 2, modulus)
    solved = {}
    if g > 1:
        for n in items:
            gi = gcd(g, n)
            if 1 < gi < n:
                solved[n] = gi
    return solved


def _backtrack(n, x, ys, c, steps):
    """Replay one batch modulo n alone to isolate a proper factor."""
    y = ys
    for _ in range(steps):
        y = (y * y + c) % n
        d = gcd(x - y, n)
        if d > 1:
            return d
    return n


def packed_rho(items, c=1, y0=2, use_p1=True):
    """Split every composite in items; returns list of (n, factor).

    One Brent walk runs modulo the product of the items (CRT packing:
    same start and polynomial for every component). Components leave
    the group as soon as a factor is found, shrinking the modulus.
    """
    items = list(items)
    modulus = 1
    for n in items:
        modulus *= n
    y = y0 % modulus
    x = y
    r = 1
    solved = []
    failed = []
    p1_done = not use_p1
    pp_done = not use_p1

    while items:
        x = y
        # Advance phase: r steps, no product accumulation.
        i = r
        while i >= 4:
            y = (y * y + c) % modulus
            y = (y * y + c) % modulus
            y = (y * y + c) % modulus
            y = (y * y + c) % modulus
            i -= 4
        while i:
            y = (y * y + c) % modulus
            i -= 1
        # Scan phase: r steps in batches, accumulating differences.
        k = 0
        while k < r and items:
            ys = y
            step = BATCH if BATCH < r - k else r - k
            q = 1
            i = step
            while i >= 2:
                y = (y * y + c) % modulus
                q *= x - y
                y = (y * y + c) % modulus
                q = q * (x - y) % modulus
                i -= 2
            if i:
                y = (y * y + c) % modulus
                q = q * (x - y) % modulus
            k += step
            g = gcd(q, modulus)
            if g == 1:
                continue
            keep = []
            drop = 1
            for n in items:
                gi = gcd(g, n)
                if gi == 1:
                    keep.append(n)
                elif gi < n:
                    solved.append((n, gi))
                    drop *= n
                else:
                    d = _backtrack(n, x % n, ys % n, c, step)
                    if 1 < d < n:
                        solved.append((n, d))
                    else:
                        failed.append(n)
                    drop *= n
            items = keep
            if items:
                modulus //= drop
                y %= modulus
                x %= modulus
        r <<= 1
        if not p1_done and r >= P1_TRIGGER_R:
            p1_done = True
            eligible = [n for n in items if n.bit_length() >= P1_MIN_BITS]
            if eligible:
                found = _p1_stage(eligible)
                if found:
                    drop = 1
                    for n, d in found.items():
                        solved.append((n, d))
                        drop *= n
                    items = [n for n in items if n not in found]
                    if items:
                        modulus //= drop
                        y %= modulus
                        x %= modulus
        if not pp_done and r >= PPLUS_TRIGGER_R:
            pp_done = True
            eligible = [n for n in items if n.bit_length() >= P1_MIN_BITS]
            if eligible and PPLUS_B1:
                found = _pplus_stage(eligible)
                if found:
                    drop = 1
                    for n, d in found.items():
                        solved.append((n, d))
                        drop *= n
                    items = [n for n in items if n not in found]
                    if items:
                        modulus //= drop
                        y %= modulus
                        x %= modulus
        if r > (1 << 22) and items:
            # Extremely unlucky walk; retry the rest individually.
            failed.extend(items)
            items = []

    for n in failed:
        solved.append((n, _rho_retry(n, c)))
    return solved


def _rho_retry(n, c):
    """Individual Brent with fresh constants until a factor appears."""
    attempt = 0
    while True:
        attempt += 1
        result = packed_rho([n], c=c + 2 * attempt, y0=2 + attempt,
                            use_p1=False)
        d = result[0][1]
        if 1 < d < n:
            return d


def factor_all(numbers):
    """Return {x: [prime factors]} for the distinct values in numbers."""
    results = {}
    queue = []
    for x in numbers:
        if x in results:
            continue
        out = []
        results[x] = out
        residual = trial_divide(x, out)
        if residual:
            queue.append((residual, x))

    prime_cache = set()
    while queue:
        pending = {}
        for n, owner in queue:
            stack = [n]
            while stack:
                m = stack.pop()
                if m == 1:
                    continue
                if m in prime_cache:
                    results[owner].append(m)
                    continue
                root = isqrt(m)
                if root * root == m:
                    stack.append(root)
                    stack.append(root)
                    continue
                if is_prime(m):
                    prime_cache.add(m)
                    results[owner].append(m)
                else:
                    pending.setdefault(m, []).append(owner)
        if not pending:
            break
        items = sorted(pending, reverse=True)
        if GROUP_MODE == "asc":
            items.reverse()
            groups = [items[i:i + GROUP_K]
                      for i in range(0, len(items), GROUP_K)]
        elif GROUP_MODE == "interleave":
            ngroups = (len(items) + GROUP_K - 1) // GROUP_K
            groups = [items[i::ngroups] for i in range(ngroups)]
        else:
            groups = [items[i:i + GROUP_K]
                      for i in range(0, len(items), GROUP_K)]
        queue = []
        for index, group in enumerate(groups):
            for n, d in packed_rho(group, use_p1=index < STAGE_GROUPS):
                for owner in pending[n]:
                    queue.append((d, owner))
                    queue.append((n // d, owner))
    return results


def solve_text(text):
    values = list(map(int, text.split()))
    if not values:
        return ""
    count = values[0]
    numbers = values[1:1 + count]
    results = factor_all(numbers)
    lines = []
    for x in numbers:
        factors = sorted(results[x])
        lines.append(" ".join(map(str, factors)))
    return "\n".join(lines) + "\n"


def main():
    in_dir = "/input"
    names = []
    if os.path.isdir(in_dir):
        names = sorted(name for name in os.listdir(in_dir)
                       if name.endswith(".in"))
    if names:
        name = names[0]
        with open(os.path.join(in_dir, name), "r") as handle:
            text = handle.read()
        output = solve_text(text)
        os.makedirs("/output", exist_ok=True)
        out_name = name[:-3] + ".out"
        with open(os.path.join("/output", out_name), "w") as handle:
            handle.write(output)
    else:
        sys.stdout.write(solve_text(sys.stdin.read()))


if __name__ == "__main__":
    main()
