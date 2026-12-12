import random
import matplotlib.pyplot as plt

# ---------- GF(256) ----------
EXP = [0] * 512
LOG = [0] * 256
x = 1
for i in range(255):
    EXP[i] = x
    LOG[x] = i
    x <<= 1
    if x & 0x100:
        x ^= 0x11D
for i in range(255, 512):
    EXP[i] = EXP[i - 255]

def mul(a, b):
    return 0 if a == 0 or b == 0 else EXP[LOG[a] + LOG[b]]

def div(a, b):
    return 0 if a == 0 else EXP[(LOG[a] - LOG[b]) % 255]

def poly_mul(p, q):
    r = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            r[i + j] ^= mul(a, b)
    return r

def poly_eval(p, x):
    y = p[0]
    for c in p[1:]:
        y = mul(y, x) ^ c
    return y

# ---------- Reed-Solomon ----------
def generator(nsym):
    g = [1]
    for i in range(nsym):
        g = poly_mul(g, [1, EXP[i]])
    return g

def rs_encode(data, nsym):
    g = generator(nsym)
    out = list(data) + [0] * nsym
    for i in range(len(data)):
        c = out[i]
        if c:
            for j in range(1, len(g)):
                out[i + j] ^= mul(g[j], c)
    return list(data) + out[len(data):]

def peval_low(p, x):
    y = 0
    for c in reversed(p):
        y = mul(y, x) ^ c
    return y

def rs_decode(msg, nsym):
    msg = list(msg)
    n = len(msg)
    S = [poly_eval(msg, EXP[i]) for i in range(nsym)]
    if max(S) == 0:
        return msg[:-nsym]
    C, B, L, m, b = [1], [1], 0, 1, 1
    for k in range(nsym):
        d = S[k]
        for i in range(1, L + 1):
            if i < len(C):
                d ^= mul(C[i], S[k - i])
        if d == 0:
            m += 1
            continue
        T = C[:]
        coef = div(d, b)
        need = m + len(B)
        if len(C) < need:
            C += [0] * (need - len(C))
        for i, bi in enumerate(B):
            C[i + m] ^= mul(coef, bi)
        if 2 * L <= k:
            L = k + 1 - L
            B, b, m = T, d, 1
        else:
            m += 1
    while len(C) > 1 and C[-1] == 0:
        C.pop()
    if L * 2 > nsym or len(C) - 1 != L:
        return None
    degs = [d for d in range(n) if peval_low(C, EXP[(255 - d) % 255]) == 0]
    if len(degs) != L:
        return None
    omega = [0] * nsym
    for i in range(nsym):
        for j in range(len(C)):
            if i + j < nsym:
                omega[i + j] ^= mul(S[i], C[j])
    dC = [C[i] if i % 2 == 1 else 0 for i in range(1, len(C))]
    for d in degs:
        X = EXP[d]
        Xinv = EXP[(255 - d) % 255]
        den = peval_low(dC, Xinv)
        if den == 0:
            return None
        e = mul(X, div(peval_low(omega, Xinv), den))
        msg[n - 1 - d] ^= e
    if max(poly_eval(msg, EXP[i]) for i in range(nsym)) != 0:
        return None
    return msg[:-nsym]

# ---------- bytes <-> DNA ----------
BASES = "ACGT"

def bytes_to_dna(data):
    s = []
    for b in data:
        for shift in (6, 4, 2, 0):
            s.append(BASES[(b >> shift) & 3])
    return "".join(s)

def dna_to_bytes(dna):
    out = []
    for i in range(0, len(dna), 4):
        b = 0
        for ch in dna[i:i + 4]:
            b = (b << 2) | BASES.index(ch)
        out.append(b)
    return out

def add_errors(dna, rate):
    d = list(dna)
    for i, ch in enumerate(d):
        if random.random() < rate:
            d[i] = random.choice(BASES)
    return "".join(d)

# ---------- experiment ----------
TEXT = "नमस्ते वाराणसी"
TRIALS = 300
RATES = [0, 0.005, 0.01, 0.02, 0.05, 0.10]
NSYMS = [10, 20, 30]

data = list(TEXT.encode("utf-8"))
results = {}
for nsym in NSYMS:
    dna = bytes_to_dna(rs_encode(data, nsym))
    row = []
    for rate in RATES:
        ok = 0
        for _ in range(TRIALS):
            noisy = add_errors(dna, rate)
            fixed = rs_decode(dna_to_bytes(noisy), nsym)
            if fixed == data:
                ok += 1
        row.append(100 * ok / TRIALS)
    results[nsym] = row
    print(f"RS({nsym}) DNA length={len(dna)}:", [f"{r:.0f}%" for r in row])

for nsym in NSYMS:
    plt.plot([r * 100 for r in RATES], results[nsym], marker="o",
             label=f"RS({nsym})")
plt.xlabel("Substitution error rate (%)")
plt.ylabel("Full message recovered (%)")
plt.title("DNA storage: Reed-Solomon protection")
plt.grid(alpha=0.3)
plt.legend()
plt.savefig("graph.png", dpi=150)
plt.show()
# ---------- Part 2: insertions and deletions ----------
def add_indels(dna, rate):
    out = []
    for ch in dna:
        r = random.random()
        if r < rate / 2:
            continue                      # deletion: letter lost
        out.append(ch)
        if r > 1 - rate / 2:
            out.append(random.choice(BASES))   # insertion: extra letter
    return "".join(out)

def fix_length(dna, n):
    return dna[:n] + "A" * max(0, n - len(dna))

INDEL_RATES = [0, 0.005, 0.01, 0.02, 0.05]
print("--- Insertions and deletions ---")
indel_results = {}
for nsym in NSYMS:
    dna = bytes_to_dna(rs_encode(data, nsym))
    row = []
    for rate in INDEL_RATES:
        ok = 0
        for _ in range(TRIALS):
            noisy = fix_length(add_indels(dna, rate), len(dna))
            if rs_decode(dna_to_bytes(noisy), nsym) == data:
                ok += 1
        row.append(100 * ok / TRIALS)
    indel_results[nsym] = row
    print(f"RS({nsym}) indel:", [f"{r:.0f}%" for r in row])

plt.figure()
for nsym in NSYMS:
    plt.plot([r * 100 for r in INDEL_RATES], indel_results[nsym],
             marker="o", label=f"RS({nsym})")
plt.xlabel("Insertion + deletion rate (%)")
plt.ylabel("Full message recovered (%)")
plt.title("Insertions and deletions break Reed-Solomon")
plt.grid(alpha=0.3)
plt.legend()
plt.savefig("graph_indel.png", dpi=150)
plt.show()
