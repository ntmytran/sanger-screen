"""Build synthetic test data: reference FASTA, .seq reads, and real .ab1 traces."""
import random, struct, os
random.seed(7)

FLANK, EXLEN = 300, 180
def rnd(n): return "".join(random.choice("ACGT") for _ in range(n))
ref = rnd(FLANK) + rnd(EXLEN) + rnd(FLANK)
EX_FROM, EX_TO = FLANK + 1, FLANK + EXLEN
os.makedirs("test", exist_ok=True)
with open("test/ref.fa", "w") as fh:
    fh.write(f">SLFN14_exon4 ENSG0001|ENST0001|chr17:1-760:-1|exon={EX_FROM}-{EX_TO}|flank={FLANK}\n")
    for i in range(0, len(ref), 60): fh.write(ref[i:i+60] + "\n")

# the edit we are screening for: exon position 60 -> G>A style substitution
EDIT_POS = EX_FROM + 59                      # 1-based in reference
ref_base = ref[EDIT_POS - 1]
alt_base = {"A": "G", "G": "A", "C": "T", "T": "C"}[ref_base]
print(f"reference {len(ref)} nt, exon {EX_FROM}-{EX_TO}, "
      f"expected edit {EDIT_POS}{ref_base}>{alt_base}")

READ_FROM, READ_TO = 150, 650                # what a primer would actually read
def sub(s, pos, base): return s[:pos-1] + base + s[pos:]
def dele(s, pos, n):   return s[:pos-1] + s[pos-1+n:]
def rc(s): return s[::-1].translate(str.maketrans("ACGT", "TGCA"))

cases = {
    "clone01_WT":            ref,
    "clone02_hom_edit":      sub(ref, EDIT_POS, alt_base),
    "clone03_del1_frameshift": dele(ref, EDIT_POS, 1),
    "clone04_del3_inframe":  dele(ref, EDIT_POS, 3),
    "clone05_offtarget_snv": sub(ref, EX_FROM + 120, alt_base),
    "clone06_reverse_primer": rc(ref),
}
for name, full in cases.items():
    seg = full[READ_FROM:READ_TO] if "reverse" not in name else full[110:610]
    with open(f"test/{name}.seq", "w") as fh:
        fh.write(seg + "\n")

# ---- minimal ABIF writer, so secondary-peak (heterozygote) calling is tested
def abif(path, bases, quals, traces, ploc):
    order = b"GATC"
    tags = []
    def add(name, num, etype, esize, n, payload): tags.append((name, num, etype, esize, n, payload))
    add(b"PBAS", 2, 2, 1, len(bases), bases.encode())
    add(b"PCON", 2, 2, 1, len(quals), bytes(quals))
    add(b"FWO_", 1, 2, 1, 4, order)
    for i, ch in enumerate(traces): add(b"DATA", 9 + i, 4, 2, len(ch), struct.pack(f">{len(ch)}h", *ch))
    add(b"PLOC", 2, 4, 2, len(ploc), struct.pack(f">{len(ploc)}h", *ploc))
    data, out = b"", []
    for t in tags:
        payload = t[5]
        if len(payload) <= 4:          # stored inside the directory entry
            inline = payload.ljust(4, b"\0")
            out.append((t[0], t[1], t[2], t[3], t[4], len(payload),
                        int.from_bytes(inline, "big")))
        else:
            out.append((t[0], t[1], t[2], t[3], t[4], len(payload),
                        128 + len(data)))
            data += payload
    tags = out
    dir_off = 128 + len(data)
    head = b"ABIF" + struct.pack(">H4sI2H3I", 101, b"tdir", 1, 1023, 28, len(tags), 28*len(tags), dir_off)
    head += b"\0" * (128 - len(head))
    directory = b"".join(struct.pack(">4sI2H4I", *t, 0) for t in tags)
    open(path, "wb").write(head + data + directory)

def trace_for(seq, het_at=(), het_alt=None):
    """4 channels, 10 datapoints per base, peak at the base centre."""
    order = "GATC"; n = len(seq); step = 10
    chans = [[0]*(n*step) for _ in range(4)]
    ploc = []
    for i, b in enumerate(seq):
        c = i*step + 5; ploc.append(c)
        main = order.index(b if b in order else "G")
        chans[main][c] = 1000
        if i+1 in het_at:                       # 1-based position in the read
            chans[order.index(het_alt[i+1])][c] = 520
    return chans, ploc

# heterozygous knock-in clone: edit present on one allele only
het_seq = ref[READ_FROM:READ_TO]
het_read_pos = EDIT_POS - READ_FROM            # 1-based within the read
abif("test/clone07_het_edit.ab1", het_seq, [40]*len(het_seq),
     *trace_for(het_seq, het_at={het_read_pos}, het_alt={het_read_pos: alt_base}))
# homozygous edit as a trace too, plus a low-quality tail
hom_seq = sub(ref, EDIT_POS, alt_base)[READ_FROM:READ_TO]
abif("test/clone08_hom_edit_trace.ab1", hom_seq,
     [40]*(len(hom_seq)-60) + [6]*60, *trace_for(hom_seq))
print("wrote", len(os.listdir("test")), "test files")
print(f"EXPECT={EDIT_POS}{ref_base}>{alt_base}")
