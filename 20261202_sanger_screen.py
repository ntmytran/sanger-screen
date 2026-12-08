#!/usr/bin/env python3
"""
sanger_screen - screen Sanger sequencing reads against an Ensembl reference
to genotype CRISPR (clustered regularly interspaced short palindromic repeats)
clones.

Two subcommands:

  fetch-ref   gene symbol + exon number  ->  reference FASTA (exon + flanks)
  screen      reference + .ab1/.seq/.fa reads  ->  TSV + HTML genotype report

Dependencies: biopython (>=1.80). Nothing else; Ensembl is queried over
plain HTTPS with the standard library.
"""

import argparse
import datetime as _dt
import time as _time
import glob
import html
import json
import os
import re
import sys
import urllib.error
import urllib.request

from Bio import Align, SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

ENSEMBL = "https://rest.ensembl.org"
RUNDATE = _dt.date.today().strftime("%Y%m%d")
IUPAC = {
    frozenset("AG"): "R", frozenset("CT"): "Y", frozenset("GC"): "S",
    frozenset("AT"): "W", frozenset("GT"): "K", frozenset("AC"): "M",
}


# ----------------------------------------------------------------- utilities
def log(msg):
    print(msg, file=sys.stderr, flush=True)


def progress(done, total, label):
    """Visible progress bar (no silent long-running steps)."""
    width = 30
    frac = 0 if not total else done / total
    bar = "#" * int(frac * width)
    sys.stderr.write(f"\r  [{bar:<{width}}] {done}/{total} {label:<28}")
    sys.stderr.flush()
    if done == total:
        sys.stderr.write("\n")


def ens_get(path, accept="application/json", tries=3):
    url = f"{ENSEMBL}{path}"
    req = urllib.request.Request(url, headers={"Content-Type": accept,
                                               "Accept": accept})
    last = None
    for attempt in range(1, tries + 1):
        try:
            with urllib.request.urlopen(req, timeout=60) as fh:
                raw = fh.read().decode()
            return json.loads(raw) if "json" in accept else raw
        except (urllib.error.URLError, urllib.error.HTTPError, OSError) as exc:
            last = exc
            log(f"  Ensembl attempt {attempt}/{tries} failed ({exc}); retrying")
    raise SystemExit(f"Could not reach Ensembl at {url}: {last}")


# ---------------------------------------------------------------- fetch-ref
def cache_dir(args):
    d = getattr(args, "cache_dir", None) or os.path.join(
        os.path.expanduser("~"), ".cache", "sanger_screen")
    os.makedirs(d, exist_ok=True)
    return d


def cached_json(args, key, path):
    """Ensembl JSON, kept on disk; gene structure does not change weekly."""
    fn = os.path.join(cache_dir(args), key + ".json")
    if not getattr(args, "no_cache", False) and os.path.exists(fn):
        try:
            with open(fn) as fh:
                log(f"  {key}: from cache")
                return json.load(fh)
        except (OSError, ValueError):
            pass
    t0 = _time.time()
    data = ens_get(path)
    log(f"  {key}: fetched from Ensembl in {_time.time() - t0:.1f} s")
    try:
        with open(fn, "w") as fh:
            json.dump(data, fh)
    except OSError:
        pass
    return data


def ref_cache_key(args):
    return (f"{args.species}_{args.gene.upper()}_"
            f"{getattr(args, 'transcript', None) or 'canonical'}_"
            f"{args.feature}{args.number}_fl{args.flank}")


def write_ref_files(args, header, seq, name):
    """Write the reference FASTA and, if asked, the tiled fragments."""
    out = args.out or f"{RUNDATE}_{name}_ref.fa"
    with open(out, "w") as fh:
        fh.write(header + "\n")
        for i in range(0, len(seq), 60):
            fh.write(seq[i:i + 60] + "\n")
    if getattr(args, "tile", 0):
        step = args.tile - args.tile_overlap
        tiles, start = [], 0
        while start < len(seq):
            tiles.append((start + 1, min(start + args.tile, len(seq))))
            if start + args.tile >= len(seq):
                break
            start += step
        tout = args.tile_out or f"{RUNDATE}_{name}_fragments.fa"
        with open(tout, "w") as fh:
            for n, (a, b) in enumerate(tiles, 1):
                fh.write(f">{name}_frag{n} ref_pos={a}-{b} len={b - a + 1}\n")
                fh.write(seq[a - 1:b] + "\n")
        log(f"  wrote {tout}  ({len(tiles)} fragments of <={args.tile} nt)")
    return out


def cmd_fetch_ref(args):
    species = args.species
    t_all = _time.time()
    # whole reference already on disk? then no network at all
    ref_fn = os.path.join(cache_dir(args), ref_cache_key(args) + ".fa")
    if not getattr(args, "no_cache", False) and os.path.exists(ref_fn):
        with open(ref_fn) as fh:
            lines = fh.read().splitlines()
        header = lines[0]
        seq = "".join(lines[1:])
        name = header[1:].split()[0]
        out = write_ref_files(args, header, seq, name)
        log(f"Reference for {args.gene} {args.feature} {args.number} "
            f"from cache ({len(seq)} nt) in {_time.time() - t_all:.2f} s "
            f"- no Ensembl call")
        log(f"  wrote {out}")
        return 0

    log(f"Looking up {args.gene} in Ensembl ({species})")
    gene = cached_json(args, f"{species}_{args.gene.upper()}_lookup",
                       f"/lookup/symbol/{species}/{args.gene}?expand=1")

    transcripts = gene.get("Transcript", [])
    if args.transcript:
        chosen = [t for t in transcripts if t["id"].startswith(args.transcript)]
        if not chosen:
            raise SystemExit(f"{args.transcript} is not a transcript of {args.gene}")
        tx = chosen[0]
    else:
        canon = [t for t in transcripts if t.get("is_canonical")]
        tx = canon[0] if canon else transcripts[0]
    log(f"  gene {gene['id']}  transcript {tx['id']}"
        f"  ({'canonical' if tx.get('is_canonical') else 'first listed'})"
        f"  strand {tx['strand']}")

    exons = tx["Exon"]
    # Ensembl lists exons 5'->3' of the transcript already.
    chrom, strand = exons[0]["seq_region_name"], tx["strand"]
    codon_g = None
    if args.feature == "aa":
        prot = (tx.get("Translation") or {}).get("id")
        if not prot:
            raise SystemExit(f"{tx['id']} is not protein coding; "
                             f"--aa needs a coding transcript")
        mp = cached_json(args, f"{args.species}_{prot}_aa{args.number}",
                         f"/map/translation/{prot}/"
                         f"{args.number}..{args.number}?")
        maps = [m for m in (mp.get("mappings") or []) if m.get("start")]
        if not maps:
            raise SystemExit(f"residue {args.number} is outside {prot} "
                             f"({tx['id']})")
        codon_g = (min(m["start"] for m in maps),
                   max(m["end"] for m in maps))
        hit = [i for i, e in enumerate(exons, 1)
               if e["start"] <= codon_g[0] <= e["end"]
               or e["start"] <= codon_g[1] <= e["end"]]
        if not hit:
            raise SystemExit(f"could not place residue {args.number} "
                             f"in an exon of {tx['id']}")
        ex = exons[hit[0] - 1]
        t_start, t_end = ex["start"], ex["end"]
        log(f"  residue {args.number} -> codon {chrom}:"
            f"{codon_g[0]}-{codon_g[1]}, which lies in exon "
            f"{hit[0]}/{len(exons)}"
            + ("; the codon is split across two exons" if len(hit) > 1 else ""))
    elif args.feature == "exon":
        if args.number < 1 or args.number > len(exons):
            raise SystemExit(f"{tx['id']} has {len(exons)} exons; "
                             f"exon {args.number} does not exist")
        ex = exons[args.number - 1]
        t_start, t_end = ex["start"], ex["end"]
    else:
        if args.number < 1 or args.number > len(exons) - 1:
            raise SystemExit(f"{tx['id']} has {len(exons) - 1} introns; "
                             f"intron {args.number} does not exist")
        a, b = exons[args.number - 1], exons[args.number]
        t_start = min(a["end"], b["end"]) + 1
        t_end = max(a["start"], b["start"]) - 1
        if t_end < t_start:
            raise SystemExit(f"intron {args.number} of {tx['id']} has "
                             f"zero length (adjacent exons)")
    t_len = t_end - t_start + 1
    if args.feature == "aa":
        total, shown = len(exons), "exon around the codon"
    elif args.feature == "exon":
        total, shown = len(exons), f"exon {args.number}/{len(exons)}"
    else:
        total, shown = len(exons) - 1, f"intron {args.number}/{len(exons) - 1}"
    log(f"  {shown}: {chrom}:{t_start}-{t_end} "
        f"({t_len} nt), fetching +/-{args.flank} nt of flanking sequence")
    if t_len > 2000:
        log(f"  note: target is {t_len} nt; one Sanger read covers "
            f"~700-900 nt, so use the fragment file to plan several reads")

    lo = max(1, t_start - args.flank)
    hi = t_end + args.flank
    region = f"{chrom}:{lo}..{hi}:{strand}"
    fasta = ens_get(f"/sequence/region/{species}/{region}?",
                    accept="text/x-fasta")
    seq = "".join(l.strip() for l in fasta.splitlines() if not l.startswith(">"))

    # target offsets within the fetched, strand-oriented sequence (1-based)
    t_from = (t_start - lo + 1) if strand == 1 else (hi - t_end + 1)
    t_to = t_from + t_len - 1

    name = f"{args.gene}_{args.feature}{args.number}"
    header = (f">{name} {gene['id']}|{tx['id']}|{chrom}:{lo}-{hi}:{strand}|"
              f"target={t_from}-{t_to}|feature={args.feature}|"
              f"flank={args.flank}")
    if codon_g:
        c_from = (codon_g[0] - lo + 1) if strand == 1 else (hi - codon_g[1] + 1)
        header += f"|codon={c_from}-{c_from + 2}|aa={args.number}"
        wt = seq[c_from - 1:c_from + 2]
        res = str(Seq(wt).translate()) if len(wt) == 3 else "?"
        log(f"  codon {args.number} = {wt} ({res}) at reference position "
            f"{c_from}-{c_from + 2}")
        if getattr(args, "aa_ref", None) and res != args.aa_ref.upper():
            raise SystemExit(
                f"--aa-ref says residue {args.number} is "
                f"{args.aa_ref.upper()}, but {tx['id']} has {res}. "
                f"Check the transcript: residue numbering is per isoform.")
    out = args.out or f"{RUNDATE}_{name}_ref.fa"
    with open(out, "w") as fh:
        fh.write(header + "\n")
        for i in range(0, len(seq), 60):
            fh.write(seq[i:i + 60] + "\n")
    log(f"  wrote {out}  ({len(seq)} nt; {args.feature} "
        f"{args.number} at {t_from}-{t_to})")

    # tiled fragments, for ordering primers / one read per fragment
    if args.tile:
        step = args.tile - args.tile_overlap
        tiles, start = [], 0
        while start < len(seq):
            tiles.append((start + 1, min(start + args.tile, len(seq))))
            if start + args.tile >= len(seq):
                break
            start += step
        tout = args.tile_out or f"{RUNDATE}_{name}_fragments.fa"
        with open(tout, "w") as fh:
            for n, (a, b) in enumerate(tiles, 1):
                fh.write(f">{name}_frag{n} ref_pos={a}-{b} len={b - a + 1}\n")
                fh.write(seq[a - 1:b] + "\n")
        log(f"  wrote {tout}  ({len(tiles)} fragments of <={args.tile} nt, "
            f"{args.tile_overlap} nt overlap)")
    return 0


# ------------------------------------------------------------- read handling
class Read:
    """One Sanger trace or text sequence."""

    def __init__(self, name, seq, qual=None, sec=None, path=""):
        self.name, self.path = name, path
        self.seq = seq.upper().replace("-", "")
        self.qual = qual or [0] * len(self.seq)
        self.sec = sec or [None] * len(self.seq)   # (base, ratio) per position
        self.orientation = "+"

    def revcomp(self):
        r = Read(self.name, str(Seq(self.seq).reverse_complement()),
                 self.qual[::-1], self.sec[::-1], self.path)
        comp = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}
        r.sec = [None if s is None else (comp.get(s[0], "N"), s[1])
                 for s in r.sec]
        r.orientation = "-" if self.orientation == "+" else "+"
        return r


def secondary_peaks(record):
    """Per-base (second base, second/first peak-height ratio) from the trace."""
    raw = record.annotations.get("abif_raw", {})
    order = raw.get("FWO_1", b"GATC")
    order = order.decode(errors="replace") if isinstance(order, bytes) \
        else str(order)
    if sorted(order) != list("ACGT"):   # unreadable tag: assume filter order
        order = "GATC"
    chans = [raw.get(f"DATA{i}") for i in (9, 10, 11, 12)]
    ploc = raw.get("PLOC2") or raw.get("PLOC1")
    if not ploc or any(c is None for c in chans):
        return [None] * len(record.seq)
    out = []
    for loc in ploc:
        if loc >= min(len(c) for c in chans):
            out.append(None)
            continue
        heights = sorted(zip((c[loc] for c in chans), order), reverse=True)
        top, second = heights[0], heights[1]
        out.append((second[1], second[0] / top[0]) if top[0] > 0 else None)
    return out[:len(record.seq)] + [None] * max(0, len(record.seq) - len(out))


def mott_trim(seq, qual, cutoff=0.01):
    """Mott trimming: keep the highest-scoring window of good-quality bases."""
    if not qual or max(qual) == 0:
        return 0, len(seq)
    scores, best, cur, best_i, cur_i = [], 0.0, 0.0, (0, len(seq)), 0
    for i, q in enumerate(qual):
        cur += cutoff - 10 ** (-q / 10.0)
        if cur < 0:
            cur, cur_i = 0.0, i + 1
        elif cur > best:
            best, best_i = cur, (cur_i, i + 1)
        scores.append(cur)
    return best_i if best > 0 else (0, len(seq))


def load_reads(paths, trim=True, qcut=0.01):
    reads = []
    for p in paths:
        ext = os.path.splitext(p)[1].lower()
        try:
            if ext == ".ab1":
                rec = SeqIO.read(p, "abi")
                seq = str(rec.seq)
                qual = rec.letter_annotations.get("phred_quality",
                                                  [0] * len(seq))
                sec = secondary_peaks(rec)
                if trim:
                    a, b = mott_trim(seq, qual, qcut)
                    seq, qual, sec = seq[a:b], qual[a:b], sec[a:b]
                reads.append(Read(os.path.basename(p), seq, qual, sec, p))
            elif ext in (".fa", ".fasta", ".fsa", ".seq", ".txt"):
                with open(p) as fh:
                    text = fh.read()
                if text.lstrip().startswith(">"):
                    recs = list(SeqIO.parse(p, "fasta"))
                else:                             # plain .seq: bases only
                    bases = "".join(c for c in text if c.isalpha())
                    recs = [SeqRecord(Seq(bases), id=os.path.basename(p))]
                for rec in recs:
                    nm = os.path.basename(p) if len(recs) == 1 else \
                        f"{os.path.basename(p)}:{rec.id}"
                    reads.append(Read(nm, str(rec.seq), path=p))
            else:
                log(f"  skipping {p} (unsupported extension {ext})")
        except Exception as exc:
            log(f"  could not read {p}: {exc}")
    return reads


# ------------------------------------------------------------ variant calling
def make_aligner():
    al = Align.PairwiseAligner()
    al.mode = "local"
    al.match_score, al.mismatch_score = 2, -4
    al.open_gap_score, al.extend_gap_score = -8, -1.5
    return al


def call_variants(ref, read, aligner, qmin, ratio, edge):
    """Align read to ref (both orientations) and list differences."""
    best = None
    for cand in (read, read.revcomp()):
        aln = aligner.align(ref, cand.seq)
        if len(aln) == 0:
            continue
        a = aln[0]
        if best is None or a.score > best[0].score:
            best = (a, cand)
    if best is None:
        return None, [], read
    aln, cand = best
    rblocks, qblocks = aln.aligned
    variants = []
    # mismatches inside aligned blocks
    for (rs, re_), (qs, qe) in zip(rblocks, qblocks):
        for k in range(re_ - rs):
            rp, qp = rs + k, qs + k
            rb, qb = ref[rp], cand.seq[qp]
            if rb == qb:
                continue
            if qp < edge or qp >= len(cand.seq) - edge:
                continue
            q = cand.qual[qp]
            if q and q < qmin:
                continue
            sec = cand.sec[qp]
            het = bool(sec and sec[1] >= ratio)
            variants.append(dict(type="SNV", ref_pos=rp + 1, read_pos=qp + 1,
                                 ref=rb, alt=qb, qual=q,
                                 zyg="het" if het else "hom",
                                 sec_ratio=round(sec[1], 2) if sec else None,
                                 sec_base=sec[0] if sec else None))
    # gaps between blocks
    for i in range(1, len(rblocks)):
        rgap = rblocks[i][0] - rblocks[i - 1][1]
        qgap = qblocks[i][0] - qblocks[i - 1][1]
        if rgap and not qgap:
            variants.append(dict(type="DEL", ref_pos=rblocks[i - 1][1] + 1,
                                 read_pos=qblocks[i - 1][1],
                                 ref=ref[rblocks[i - 1][1]:rblocks[i][0]],
                                 alt="-", length=-rgap, qual=None, zyg="?"))
        elif qgap and not rgap:
            ins = cand.seq[qblocks[i - 1][1]:qblocks[i][0]]
            variants.append(dict(type="INS", ref_pos=rblocks[i - 1][1],
                                 read_pos=qblocks[i - 1][1] + 1,
                                 ref="-", alt=ins, length=qgap,
                                 qual=None, zyg="?"))
        elif qgap and rgap:
            variants.append(dict(type="COMPLEX", ref_pos=rblocks[i - 1][1] + 1,
                                 read_pos=qblocks[i - 1][1] + 1,
                                 ref=ref[rblocks[i - 1][1]:rblocks[i][0]],
                                 alt=cand.seq[qblocks[i - 1][1]:qblocks[i][0]],
                                 length=qgap - rgap, qual=None, zyg="?"))
    # heterozygous positions that match the reference base but show a second
    # peak: the hallmark of a heterozygous knock-in clone
    for (rs, re_), (qs, qe) in zip(rblocks, qblocks):
        for k in range(re_ - rs):
            rp, qp = rs + k, qs + k
            if ref[rp] != cand.seq[qp]:
                continue
            sec = cand.sec[qp]
            if not sec or sec[1] < ratio:
                continue
            if qp < edge or qp >= len(cand.seq) - edge:
                continue
            variants.append(dict(type="SNV", ref_pos=rp + 1, read_pos=qp + 1,
                                 ref=ref[rp], alt=sec[0], qual=cand.qual[qp],
                                 zyg="het", sec_ratio=round(sec[1], 2),
                                 sec_base=sec[0]))
    variants.sort(key=lambda v: v["ref_pos"])
    return aln, variants, cand


def hgvs_like(v, exon=None):
    pos = v["ref_pos"]
    tag = f"g.{pos}"
    if exon and exon[0] <= pos <= exon[1]:
        tag = f"exon+{pos - exon[0] + 1}"
    if v["type"] == "SNV":
        code = IUPAC.get(frozenset(v["ref"] + v["alt"]), v["alt"]) \
            if v["zyg"] == "het" else v["alt"]
        return f"{tag}{v['ref']}>{code}"
    if v["type"] == "DEL":
        return f"{tag}del{v['ref']}"
    if v["type"] == "INS":
        return f"{tag}ins{v['alt']}"
    return f"{tag}{v['ref']}>{v['alt']}"


def codon_effect(ref, codon, variants):
    """Translate the targeted codon before and after the clone's changes."""
    if not codon:
        return None
    a, b = codon
    if b - a + 1 != 3 or b > len(ref):
        return None
    wt = ref[a - 1:b]
    mut = list(wt)
    touched = []
    for v in variants:
        if v["type"] == "SNV" and a <= v["ref_pos"] <= b:
            mut[v["ref_pos"] - a] = v["alt"]
            touched.append(v)
        elif v["type"] in ("DEL", "INS", "COMPLEX") and \
                a - 3 <= v["ref_pos"] <= b + 3:
            return dict(wt_codon=wt, mut_codon=None, wt_aa=str(Seq(wt).translate()),
                        mut_aa=None, zyg="?", disrupted=True)
    mut = "".join(mut)
    if mut == wt:
        return None
    return dict(wt_codon=wt, mut_codon=mut,
                wt_aa=str(Seq(wt).translate()),
                mut_aa=str(Seq(mut).translate()),
                zyg="het" if any(v["zyg"] == "het" for v in touched) else "hom",
                disrupted=False)


def donor_markers(ref, donor_path, spec, exon, aligner):
    """Changes the HDR donor is expected to carry: silent/PAM-blocking edits.

    Either read them from the donor sequence (every difference from the
    reference) or take them as an explicit list.
    """
    marks = {}
    if donor_path:
        rec = next(SeqIO.parse(donor_path, "fasta"), None)
        if rec is None:
            raise SystemExit(f"{donor_path} holds no FASTA sequence")
        d = Read(os.path.basename(donor_path), str(rec.seq).upper())
        aln, dvars, cand = call_variants(ref, d, aligner, 0, 1.01, 0)
        if aln is None:
            raise SystemExit(f"{donor_path} does not align to the reference")
        for v in dvars:
            if v["type"] == "SNV":
                marks[v["ref_pos"]] = v["alt"]
        log(f"  donor {os.path.basename(donor_path)}: {len(marks)} "
            f"substitution(s) relative to the reference"
            + (f", {len(dvars) - len(marks)} indel(s) ignored"
               if len(dvars) > len(marks) else ""))
    for chunk in (spec or "").replace(",", " ").split():
        c = chunk.strip()
        base = exon[0] - 1 if (c.lower().startswith("exon+") and exon) else 0
        c = c[5:] if c.lower().startswith("exon+") else c
        digits = "".join(ch for ch in c if ch.isdigit())
        rest = c[len(digits):]
        if ">" not in rest:
            raise SystemExit(f"--silent entry '{chunk}' must look like "
                             f"exon+698A>G or 998A>G")
        r, a = rest.split(">")
        pos = base + int(digits)
        if r and ref[pos - 1] != r.upper():
            raise SystemExit(f"--silent says reference {r} at {pos}, "
                             f"but the reference has {ref[pos - 1]}")
        marks[pos] = a.upper()
    return marks


def classify(variants, exon, expect, feature="exon", effect=None, marks=None):
    """Per-clone verdict: WT, the expected edit, or something else."""
    if not variants:
        return "WT", "no difference from reference"
    feature = "exon" if feature == "aa" else feature
    indel = sum(v.get("length", 0) for v in variants
                if v["type"] in ("DEL", "INS", "COMPLEX"))
    in_exon = [v for v in variants
               if exon and exon[0] <= v["ref_pos"] <= exon[1]]
    notes = []
    marks = marks or {}
    found = [v for v in variants if v["type"] == "SNV"
             and marks.get(v["ref_pos"]) == v["alt"]]
    mark_note = ""
    if marks:
        zygs = {v["zyg"] for v in found}
        mark_note = (f"donor marker(s) {len(found)}/{len(marks)}"
                     + (f" ({'/'.join(sorted(zygs))})" if zygs else ""))

    def rest(keep):
        """Differences that are neither the edit nor a donor marker."""
        return [v for v in variants if v not in keep and v not in found]

    if marks and not expect:
        if found:
            tag = "DONOR_MARKERS"
            extra = rest([])
            notes.append(mark_note)
            if extra:
                notes.append(f"{len(extra)} further difference(s)")
            return (tag if not extra else tag + "+OTHER"), "; ".join(notes)
    if expect and expect.get("kind") == "protein":
        if effect and effect.get("mut_aa") == expect["alt_aa"]:
            zyg = effect["zyg"]
            notes.append(f"{expect['label']} present ({zyg}): "
                         f"{effect['wt_codon']}>{effect['mut_codon']}")
            in_codon = [v for v in variants
                        if expect["codon"][0] <= v["ref_pos"]
                        <= expect["codon"][1]]
            extra = rest(in_codon)
            if mark_note:
                notes.append(mark_note)
            if extra:
                notes.append(f"{len(extra)} further difference(s)")
            tag = {"het": "HET_KNOCK-IN", "hom": "HOM_KNOCK-IN"}.get(
                zyg, "OTHER_VARIANT")
            return (tag if not extra else tag + "+OTHER"), "; ".join(notes)
        if found:
            # the donor got in but the intended change did not
            extra = rest([])
            notes.append(mark_note + ", but the expected edit is absent")
            if extra:
                notes.append(f"{len(extra)} further difference(s)")
            return "DONOR_NO_EDIT", "; ".join(notes)
    if expect and expect.get("kind") != "protein":
        hits = [v for v in variants if v["type"] == "SNV"
                and v["ref_pos"] == expect["pos"] and v["alt"] == expect["alt"]]
        if hits:
            zyg = hits[0]["zyg"]
            others = rest(hits)
            notes.append(f"expected edit present ({zyg})")
            if mark_note:
                notes.append(mark_note)
            if others:
                notes.append(f"{len(others)} further difference(s)")
            tag = {"het": "HET_KNOCK-IN", "hom": "HOM_KNOCK-IN"}[zyg]
            return (tag if not others else tag + "+OTHER"), "; ".join(notes)
        if found:
            others = rest([])
            notes.append(mark_note + ", but the expected edit is absent")
            if others:
                notes.append(f"{len(others)} further difference(s)")
            return "DONOR_NO_EDIT", "; ".join(notes)
    if indel:
        if effect and effect.get("disrupted"):
            frame = "frameshift (knock-out candidate)" if abs(indel) % 3 \
                else "in-frame"
            return "INDEL", (f"net {indel:+d} nt through the targeted codon, "
                             f"{frame}")
        if feature == "exon" and exon and in_exon:
            frame = "frameshift (knock-out candidate)" if abs(indel) % 3 \
                else "in-frame indel"
            return "INDEL", f"net {indel:+d} nt in exon, {frame}"
        where = f" in {feature}" if exon and in_exon else ""
        return "INDEL", f"net {indel:+d} nt{where}"
    het = any(v["zyg"] == "het" for v in variants)
    return ("OTHER_VARIANT",
            f"{len(variants)} substitution(s)"
            f"{', heterozygous' if het else ''}"
            f"{f', {len(in_exon)} in {feature}' if exon else ''}")


# ----------------------------------------------------------------- reporting
def aln_text(aln, width=90):
    try:
        return str(aln)
    except Exception:
        return ""


def write_html(path, refname, ref, exon, rows, expect, hidden=0):
    def ruler_mark(i):
        return exon and exon[0] <= i + 1 <= exon[1]

    css = """
body{font:14px/1.5 -apple-system,Segoe UI,Roboto,sans-serif;margin:2rem;color:#1d1d1f}
h1{font-size:1.4rem} h2{font-size:1.05rem;margin-top:2rem}
table{border-collapse:collapse;width:100%;margin:1rem 0}
th,td{border-bottom:1px solid #e3e3e6;padding:.4rem .6rem;text-align:left;font-size:13px}
th{background:#f6f6f8}
code,pre{font-family:ui-monospace,SFMono-Regular,Menlo,monospace}
pre{background:#fafafa;border:1px solid #ececf0;border-radius:6px;padding:.7rem;overflow-x:auto;font-size:12px}
.v{background:#ffd8d8;font-weight:700;border-radius:2px}
.h{background:#ffe9b3;font-weight:700;border-radius:2px}
.e{background:#d8f0d8;font-weight:700;border-radius:2px}
.ex{border-bottom:2px solid #4a7fd4}
.tag{display:inline-block;padding:.1rem .45rem;border-radius:10px;font-size:11px;font-weight:700}
.WT{background:#e8e8ed} .HET{background:#cfe6cf} .HOM{background:#b7dcb7}
.IND{background:#ffd9b3}.DON{background:#d6e4fb} .OTH{background:#ffd8d8} .FAIL{background:#eee;color:#888}
small{color:#6a6a70}
"""
    def tagclass(call):
        if call.startswith("DONOR"): return "DON"
        if call == "WT": return "WT"
        if call.startswith("HET"): return "HET"
        if call.startswith("HOM"): return "HOM"
        if call == "INDEL": return "IND"
        if call in ("NO_ALIGNMENT", "TARGET_NOT_READ",
                    "TARGET_PARTIAL"): return "FAIL"
        return "OTH"

    out = [f"<!doctype html><meta charset=utf-8><title>Sanger screen "
           f"{html.escape(refname)}</title><style>{css}</style>",
           f"<h1>Sanger clone screen &mdash; {html.escape(refname)}</h1>",
           f"<small>{RUNDATE} &middot; reference {len(ref)} nt"
           + (f" &middot; exon at {exon[0]}&ndash;{exon[1]}" if exon else "")
           + (f" &middot; expected edit {expect['label']}" if expect else "")
           + (f" &middot; {hidden} wild-type clone(s) not shown" if hidden else "")
           + " &middot; red = substitution, amber = heterozygous (double peak),"
             " green = expected edit</small>",
           "<table><tr><th>Clone</th><th>Call</th><th>Changes</th>"
           "<th>Notes</th><th>Read</th><th>Score</th></tr>"]
    for r in rows:
        out.append(
            f"<tr><td><code>{html.escape(r['name'])}</code></td>"
            f"<td><span class='tag {tagclass(r['call'])}'>{r['call']}</span></td>"
            f"<td>{html.escape(r['changes']) or '&ndash;'}</td>"
            f"<td>{html.escape(r['notes'])}</td>"
            f"<td>{r['len']} nt, {r['orient']}, cov {r['cov']}<br>"
            f"<small>ref {r.get('span', '-')}</small></td>"
            f"<td>{r['score']}</td></tr>")
    out.append("</table>")
    for r in rows:
        out.append(f"<h2>{html.escape(r['name'])} "
                   f"<span class='tag {tagclass(r['call'])}'>{r['call']}</span></h2>")
        if r["variants"]:
            out.append("<table><tr><th>Type</th><th>Ref pos</th><th>Change</th>"
                       "<th>Zygosity</th><th>2nd peak</th><th>Phred</th>"
                       "<th>Read pos</th></tr>")
            for v in r["variants"]:
                sec = f"{v.get('sec_base') or ''} {v.get('sec_ratio') or ''}"
                out.append(
                    f"<tr><td>{v['type']}</td><td>{v['ref_pos']}</td>"
                    f"<td><code>{html.escape(hgvs_like(v, exon))}</code></td>"
                    f"<td>{v['zyg']}</td><td>{html.escape(sec.strip())}</td>"
                    f"<td>{v['qual'] if v['qual'] is not None else ''}</td>"
                    f"<td>{v['read_pos']}</td></tr>")
            out.append("</table>")
        if r["aln"]:
            out.append(f"<pre>{html.escape(r['aln'])}</pre>")
    with open(path, "w") as fh:
        fh.write("\n".join(out))


# -------------------------------------------------------------------- screen
def parse_expect(spec, ref, exon, codon=None, aa_n=None):
    """--expect  '350G>A', 'exon+42G>A' (coordinates) or 'p.K219N' (protein)."""
    if not spec:
        return None
    s = spec.strip()
    prot = re.fullmatch(r"p?\.?([A-Za-z])(\d+)([A-Za-z*])", s)
    if prot:
        wt_aa, num, alt_aa = prot.group(1).upper(), int(prot.group(2)), \
            prot.group(3).upper()
        if not codon:
            raise SystemExit(
                f"--expect {spec} is a protein change, so the reference must "
                f"have been fetched with --aa (it carries no codon position)")
        if aa_n and num != aa_n:
            raise SystemExit(f"--expect {spec} is residue {num}, but this "
                             f"reference was built around residue {aa_n}")
        have = str(Seq(ref[codon[0] - 1:codon[1]]).translate())
        if have != wt_aa:
            raise SystemExit(f"--expect {spec} says the wild-type residue is "
                             f"{wt_aa}, but the reference codon encodes {have}")
        return dict(kind="protein", wt_aa=wt_aa, alt_aa=alt_aa, codon=codon,
                    label=f"p.{wt_aa}{num}{alt_aa}")
    base = exon[0] - 1 if (s.lower().startswith("exon+") and exon) else 0
    s = s[5:] if s.lower().startswith("exon+") else s
    digits = "".join(c for c in s if c.isdigit())
    rest = s[len(digits):]
    if ">" not in rest:
        raise SystemExit("--expect must look like 350G>A or exon+42G>A")
    r, a = rest.split(">")
    pos = base + int(digits)
    if r and ref[pos - 1] != r.upper():
        raise SystemExit(f"--expect says reference {r} at {pos} "
                         f"but the reference has {ref[pos - 1]}")
    return dict(kind="dna", pos=pos, ref=ref[pos - 1], alt=a.upper(),
                label=spec)


def cmd_inspect(args):
    """Dump the raw trace evidence at chosen positions, with no thresholds.

    Answers 'why was this clone not called heterozygous?': the position may be
    outside the read, trimmed off, inside the ignored edge margin, or carrying
    a second peak just below --het-ratio.
    """
    rec = next(SeqIO.parse(args.ref, "fasta"))
    ref, refname = str(rec.seq).upper(), rec.id
    codon = None
    for field in rec.description.split("|"):
        if field.startswith("codon="):
            a, b = field[6:].split("-")
            codon = (int(a), int(b))

    if args.pos:
        want = []
        for chunk in args.pos.replace(",", " ").split():
            if "-" in chunk:
                a, b = chunk.split("-")
                want += list(range(int(a), int(b) + 1))
            else:
                want.append(int(chunk))
    elif codon:
        want = list(range(codon[0], codon[1] + 1))
        log(f"No --pos given; inspecting the targeted codon {codon[0]}-"
            f"{codon[1]}")
    else:
        raise SystemExit("give --pos (e.g. 660-662) or use a reference "
                         "fetched with --aa, which records the codon")

    paths = []
    for item in args.sanger:
        if os.path.isdir(item):
            for ext in ("ab1", "seq", "fa", "fasta", "fsa", "txt"):
                paths += sorted(glob.glob(os.path.join(item, f"*.{ext}")))
        else:
            paths += sorted(glob.glob(item))
    paths = [q for q in dict.fromkeys(paths)
             if os.path.abspath(q) != os.path.abspath(args.ref)]
    if not paths:
        raise SystemExit("no .ab1/.seq/.fasta files found")

    aligner = make_aligner()
    print(f"# reference {refname}, positions "
          f"{', '.join(str(w) for w in want)}")
    print("clone\tref_pos\tref\tcalled\tphred\tread_pos\tstatus"
          "\tsecond_base\tsecond_ratio\theights")
    for path in paths:
        name = os.path.basename(path)
        # untrimmed, so we can tell 'trimmed off' from 'not covered'
        full = load_reads([path], trim=False)
        if not full:
            print(f"{name}\t-\t-\t-\t-\t-\tunreadable\t-\t-\t-")
            continue
        raw = full[0]
        # where Mott trimming would have cut, in untrimmed read coordinates
        t_a, t_b = (0, len(raw.seq)) if args.no_trim else \
            mott_trim(raw.seq, raw.qual, args.trim_cutoff)
        aln, _vars, cand = call_variants(ref, raw, aligner, 0, 1.01, 0)
        if aln is None:
            print(f"{name}\t-\t-\t-\t-\t-\tno_alignment\t-\t-\t-")
            continue
        rb, qb = aln.aligned
        for w in want:
            qp = None
            for (rs, re_), (qs, qe) in zip(rb, qb):
                if rs < w <= re_:
                    qp = qs + (w - 1 - rs)
                    break
            if qp is None:
                print(f"{name}\t{w}\t{ref[w - 1]}\t-\t-\t-\t"
                      f"not_covered_by_read\t-\t-\t-")
                continue
            base, q = cand.seq[qp], cand.qual[qp]
            sec = cand.sec[qp]
            # the trim window was measured on the forward read; if the read
            # aligned reverse-complemented, mirror it into those coordinates
            L = len(cand.seq)
            lo, hi = (t_a, t_b) if cand.orientation == raw.orientation \
                else (L - t_b, L - t_a)
            flags = []
            if not (lo <= qp < hi):
                flags.append(f"trimmed_off(kept_{lo + 1}-{hi})")
            if qp < args.edge or qp >= L - args.edge:
                flags.append(f"within_edge_margin({args.edge})")
            if q and q < args.min_qual:
                flags.append(f"phred_below_{args.min_qual}")
            heights = "-"
            if sec:
                heights = f"2nd={sec[0]}:{sec[1]:.2f}"
                if args.het_ratio > sec[1] >= 0.10:
                    flags.append(f"second_peak_{sec[1]:.2f}_below_het_ratio_"
                                 f"{args.het_ratio}")
            status = ";".join(flags) if flags else "ok"
            print(f"{name}\t{w}\t{ref[w - 1]}\t{base}\t{q}\t{qp + 1}\t"
                  f"{status}\t{sec[0] if sec else '-'}\t"
                  f"{round(sec[1], 3) if sec else '-'}\t{heights}")
    return 0


def cmd_screen(args):
    rec = next(SeqIO.parse(args.ref, "fasta"))
    ref, refname = str(rec.seq).upper(), rec.id
    exon, feature, codon, aa_n = None, "exon", None, None
    for field in rec.description.split("|"):
        if field.startswith(("exon=", "target=")):
            a, b = field.split("=", 1)[1].split("-")
            exon = (int(a), int(b))
        elif field.startswith("feature="):
            feature = field[8:]
        elif field.startswith("codon="):
            a, b = field[6:].split("-")
            codon = (int(a), int(b))
        elif field.startswith("aa="):
            aa_n = int(field[3:])
    expect = parse_expect(args.expect, ref, exon, codon, aa_n)
    marks = donor_markers(ref, getattr(args, "donor", None),
                          getattr(args, "silent", None), exon, make_aligner())
    if marks and expect:
        if expect.get("kind") == "protein":
            drop = [q for q in marks
                    if expect["codon"][0] <= q <= expect["codon"][1]]
        else:
            drop = [q for q in marks if q == expect["pos"]]
        for q in drop:
            marks.pop(q)
        if drop:
            log(f"  donor also carries the intended edit at "
                f"{', '.join(str(q) for q in sorted(drop))}; counted as the "
                f"edit, not as a marker")
    if marks:
        log("  silent/PAM donor marker(s), treated as evidence of editing: "
            + ", ".join(f"{p}{ref[p - 1]}>{a}"
                        for p, a in sorted(marks.items())))

    paths = []
    for item in args.sanger:
        if os.path.isdir(item):
            for ext in ("ab1", "seq", "fa", "fasta", "fsa", "txt"):
                paths += sorted(glob.glob(os.path.join(item, f"*.{ext}")))
        else:
            paths += sorted(glob.glob(item))
    refabs = os.path.abspath(args.ref)
    paths = [q for q in dict.fromkeys(paths)
             if os.path.abspath(q) != refabs]
    if not paths:
        raise SystemExit("no .ab1/.seq/.fasta files found")
    log(f"Reference {refname}: {len(ref)} nt"
        + (f", exon {exon[0]}-{exon[1]}" if exon else "")
        + (f", expecting {expect['label']}" if expect else ""))
    log(f"Reading {len(paths)} file(s)")
    reads = load_reads(paths, trim=not args.no_trim, qcut=args.trim_cutoff)

    aligner = make_aligner()
    rows = []
    log("Aligning and calling")
    for i, read in enumerate(reads, 1):
        progress(i, len(reads), read.name[:28])
        if len(read.seq) < 30:
            rows.append(dict(name=read.name, call="NO_ALIGNMENT", changes="",
                             notes="read too short after trimming",
                             len=len(read.seq), orient="?", cov="0%",
                             span="-", score=0,
                             variants=[], aln=""))
            continue
        aln, variants, cand = call_variants(ref, read, aligner, args.min_qual,
                                            args.het_ratio, args.edge)
        if aln is None or aln.score < args.min_score:
            rows.append(dict(name=read.name, call="NO_ALIGNMENT", changes="",
                             notes=f"alignment score {0 if aln is None else int(aln.score)}"
                                   f" below --min-score {args.min_score}",
                             len=len(read.seq), orient=cand.orientation,
                             cov="0%", span="-",
                             score=0 if aln is None else int(aln.score),
                             variants=[], aln=""))
            continue
        rb = aln.aligned[0]
        covered = sum(b - a for a, b in rb)
        spans = [(a + 1, b) for a, b in rb]          # 1-based, inclusive
        span_lo, span_hi = spans[0][0], spans[-1][1]

        def covers(q):
            return any(a <= q <= b for a, b in spans)

        # positions this clone must be read at for the call to mean anything
        if codon:
            targets = list(range(codon[0], codon[1] + 1))
            tgt_label = f"codon {aa_n} ({codon[0]}-{codon[1]})"
        elif expect and expect.get("kind") != "protein":
            targets = [expect["pos"]]
            tgt_label = f"position {expect['pos']}"
        else:
            targets = []
            tgt_label = ""
        unread = [q for q in targets if not covers(q)]
        marks_read = {q: a for q, a in marks.items() if covers(q)}
        marks_unread = [q for q in marks if not covers(q)]

        effect = codon_effect(ref, codon, variants)
        call, notes = classify(variants, exon, expect, feature, effect,
                               marks_read)
        # a position that was never read is not evidence of anything
        if targets and len(unread) == len(targets):
            call = "TARGET_NOT_READ"
            notes = (f"{tgt_label} lies outside this read, which covers "
                     f"reference {span_lo}-{span_hi}"
                     + (f"; {len(variants)} difference(s) elsewhere"
                        if variants else ""))
        elif unread:
            notes += ("; " if notes else "") + (
                f"{len(unread)} of {len(targets)} codon base(s) not read "
                f"(read covers {span_lo}-{span_hi})")
            if call == "WT":
                # wild type is not a safe conclusion from an unread base
                call = "TARGET_PARTIAL"
        if marks_unread:
            notes += ("; " if notes else "") + (
                f"{len(marks_unread)} donor marker(s) outside the read")
        if effect and expect is None:
            notes += ("; " if notes else "") + (
                f"codon {aa_n} disrupted by an indel" if effect["disrupted"]
                else f"p.{effect['wt_aa']}{aa_n}{effect['mut_aa']} "
                     f"({effect['wt_codon']}>{effect['mut_codon']}, "
                     f"{effect['zyg']})")
        rows.append(dict(
            name=read.name, call=call,
            changes=", ".join(hgvs_like(v, exon) for v in variants[:6])
                    + (" ..." if len(variants) > 6 else ""),
            notes=notes, len=len(cand.seq), orient=cand.orientation,
            cov=f"{100 * covered // max(1, len(ref))}%",
            span=f"{span_lo}-{span_hi}",
            score=int(aln.score), variants=variants,
            aln=aln_text(aln) if not args.no_alignments else ""))

    allrows, hidden = list(rows), 0
    if args.only_different:
        rows = [r for r in rows if r["call"] != "WT"]   # TARGET_NOT_READ stays
        hidden = len(allrows) - len(rows)
        log(f"\n  {hidden} wild-type clone(s) hidden (--only-different)")
    # most interesting clones first
    order = {"TARGET_NOT_READ": -1, "TARGET_PARTIAL": -1,
             "HET_KNOCK-IN": 0, "HOM_KNOCK-IN": 1,
             "DONOR_NO_EDIT": 2,
             "DONOR_MARKERS": 3, "INDEL": 4, "OTHER_VARIANT": 5, "WT": 6,
             "NO_ALIGNMENT": 7}
    rows.sort(key=lambda r: (order.get(r["call"].split("+")[0], 9), r["name"]))

    os.makedirs(args.outdir, exist_ok=True)
    safe = "".join(c if (c.isalnum() or c in "._-") else "_"
                   for c in refname) or "reference"
    stem = os.path.join(args.outdir, f"{RUNDATE}_{safe}")
    tsv = f"{stem}_screen.tsv"
    with open(tsv, "w") as fh:
        fh.write("clone\tcall\tchanges\tnotes\tread_len\torientation"
                 "\tref_coverage\tref_range_read\taln_score\n")
        for r in rows:
            fh.write(f"{r['name']}\t{r['call']}\t{r['changes']}\t{r['notes']}"
                     f"\t{r['len']}\t{r['orient']}\t{r['cov']}"
                     f"\t{r.get('span', '-')}\t{r['score']}\n")
    var = f"{stem}_variants.tsv"
    with open(var, "w") as fh:
        fh.write("clone\ttype\tref_pos\tin_exon\tref\talt\tzygosity"
                 "\tsecond_base\tsecond_peak_ratio\tphred\tread_pos\tcall\n")
        for r in rows:
            for v in r["variants"]:
                fh.write(f"{r['name']}\t{v['type']}\t{v['ref_pos']}\t"
                         f"{'yes' if exon and exon[0] <= v['ref_pos'] <= exon[1] else 'no'}\t"
                         f"{v['ref']}\t{v['alt']}\t{v['zyg']}\t"
                         f"{v.get('sec_base') or ''}\t{v.get('sec_ratio') or ''}\t"
                         f"{v['qual'] if v['qual'] is not None else ''}\t"
                         f"{v['read_pos']}\t{hgvs_like(v, exon)}\n")
    htm = f"{stem}_report.html"
    write_html(htm, refname, ref, exon, rows, expect, hidden)

    log("")
    counts = {}
    for r in allrows:
        counts[r["call"]] = counts.get(r["call"], 0) + 1
    for k in sorted(counts):
        log(f"  {k:<18} {counts[k]}")
    log(f"\n  {tsv}\n  {var}\n  {htm}")
    return 0


# ---------------------------------------------------------------------- main
def main():
    p = argparse.ArgumentParser(
        prog="sanger_screen",
        description="Screen Sanger reads against an Ensembl reference to "
                    "genotype CRISPR clones.")
    sub = p.add_subparsers(dest="cmd", required=True)

    f = sub.add_parser("fetch-ref", help="download exon + flanks from Ensembl")
    f.add_argument("--gene", required=True, help="gene symbol, e.g. SLFN14")
    f.add_argument("--exon", type=int, dest="exon_n",
                   help="exon number within the transcript (1-based)")
    f.add_argument("--intron", type=int, dest="intron_n",
                   help="intron number; intron N lies between exons N and N+1")
    f.add_argument("--aa", type=int, dest="aa_n",
                   help="amino-acid (residue) number of the expected change; "
                        "the exon holding that codon is fetched")
    f.add_argument("--aa-ref", help="wild-type residue expected at --aa "
                                    "(e.g. K), checked against the transcript")
    f.add_argument("--transcript", help="ENST id; default = Ensembl canonical")
    f.add_argument("--species", default="homo_sapiens")
    f.add_argument("--flank", type=int, default=300,
                   help="intronic flank on each side (default 300)")
    f.add_argument("--tile", type=int, default=350,
                   help="also write fragments of this length (0 = off)")
    f.add_argument("--tile-overlap", type=int, default=50)
    f.add_argument("--out"); f.add_argument("--tile-out")
    f.set_defaults(func=cmd_fetch_ref)

    s = sub.add_parser("screen", help="compare reads with the reference")
    s.add_argument("--ref", required=True, help="reference FASTA from fetch-ref")
    s.add_argument("--sanger", nargs="+", required=True,
                   help="directories, files or globs of .ab1/.seq/.fasta")
    s.add_argument("--expect", help="expected edit, e.g. 350G>A or exon+42G>A")
    s.add_argument("--outdir", default=".")
    s.add_argument("--min-qual", type=int, default=20,
                   help="minimum Phred for a substitution call (default 20)")
    s.add_argument("--het-ratio", type=float, default=0.3,
                   help="second/first peak ratio calling heterozygosity "
                        "(default 0.3)")
    s.add_argument("--edge", type=int, default=20,
                   help="ignore this many bases at each read end (default 20)")
    s.add_argument("--min-score", type=float, default=200)
    s.add_argument("--trim-cutoff", type=float, default=0.01,
                   help="Mott trimming error cutoff (default 0.01 ~ Q20)")
    s.add_argument("--no-trim", action="store_true")
    s.add_argument("--no-alignments", action="store_true",
                   help="omit alignment blocks from the HTML report")
    s.add_argument("--only-different", action="store_true",
                   help="report only clones that differ from the reference; "
                        "wild-type clones are counted but left out of the "
                        "tables and the HTML report")
    s.set_defaults(func=cmd_screen)

    s.add_argument("--donor", help="HDR donor FASTA; every substitution it "
                                   "carries relative to the reference counts "
                                   "as a donor marker, not as an off-target "
                                   "difference")
    s.add_argument("--silent", help="donor markers given by hand, e.g. "
                                    "'exon+698A>G,exon+703T>A'")

    i = sub.add_parser("inspect",
                       help="show raw trace evidence at given positions, "
                            "with no thresholds applied")
    i.add_argument("--ref", required=True)
    i.add_argument("--sanger", nargs="+", required=True)
    i.add_argument("--pos", help="reference position(s): 660, 660-662, "
                                 "or '660 998'. Default: the --aa codon")
    i.add_argument("--het-ratio", type=float, default=0.3)
    i.add_argument("--min-qual", type=int, default=20)
    i.add_argument("--edge", type=int, default=20)
    i.add_argument("--trim-cutoff", type=float, default=0.01)
    i.add_argument("--no-trim", action="store_true")
    i.set_defaults(func=cmd_inspect)

    args = p.parse_args()
    if args.cmd == "fetch-ref":
        given = [(k, v) for k, v in (("exon", args.exon_n),
                                     ("intron", args.intron_n),
                                     ("aa", args.aa_n)) if v is not None]
        if len(given) != 1:
            p.error("give exactly one of --exon, --intron or --aa")
        args.feature, args.number = given[0]
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
