#!/usr/bin/env python3
"""
Local upload page for sanger_screen - the CRISP-ID-style workflow:
type a gene symbol and exon number, drop in a whole plate of .ab1 files,
get back only the clones that differ from the reference.

    pip install --progress-bar on "biopython>=1.80" flask
    python 20261202_sanger_screen_web.py          # then open the printed URL

Runs on 127.0.0.1 only; nothing is uploaded anywhere. Files are written to a
temporary directory and deleted when the request finishes.
"""

import argparse
import datetime as _dt
import html
import importlib.util
import io
import os
import shutil
import sys
import tempfile
import types
import zipfile

from flask import Flask, Response, request, send_file

# When frozen into a desktop app by PyInstaller the engine travels inside the
# bundle, which is unpacked to sys._MEIPASS at launch; otherwise it sits next
# to this file.
HERE = getattr(sys, "_MEIPASS", None) or \
    os.path.dirname(os.path.abspath(__file__))
ENGINE = os.path.join(HERE, "20261202_sanger_screen.py")
RUNDATE = _dt.date.today().strftime("%Y%m%d")

if not os.path.exists(ENGINE):
    sys.exit(f"cannot find {ENGINE} - keep both scripts in the same folder")
_spec = importlib.util.spec_from_file_location("sanger_engine", ENGINE)
ss = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ss)

app = Flask(__name__)
app.config["MAX_CONTENT_LENGTH"] = 256 * 1024 * 1024      # a full plate of .ab1
LAST = {}                                                  # last run, for download

CSS = """
*{box-sizing:border-box}
body{font:14px/1.55 -apple-system,Segoe UI,Roboto,sans-serif;margin:0;
 background:#f5f5f7;color:#1d1d1f}
.wrap{max-width:1040px;margin:0 auto;padding:2rem 1.25rem 4rem}
h1{font-size:1.5rem;margin:0 0 .25rem}
.sub{color:#6a6a70;margin:0 0 1.5rem}
.card{background:#fff;border:1px solid #e3e3e6;border-radius:10px;
 padding:1.25rem;margin-bottom:1.25rem}
label{display:block;font-weight:600;font-size:12px;text-transform:uppercase;
 letter-spacing:.04em;color:#6a6a70;margin-bottom:.3rem}
input[type=text],input[type=number]{width:100%;padding:.5rem .6rem;
 border:1px solid #d2d2d7;border-radius:6px;font:inherit}
.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(170px,1fr));
 gap:1rem}
.drop{border:2px dashed #c7c7cc;border-radius:10px;padding:1.6rem;
 text-align:center;color:#6a6a70;background:#fafafa;cursor:pointer}
.drop.on{border-color:#4a7fd4;background:#eef4fd;color:#2b5fb8}
button{background:#1d1d1f;color:#fff;border:0;border-radius:7px;
 padding:.65rem 1.3rem;font:inherit;font-weight:600;cursor:pointer}
button.ghost{background:#fff;color:#1d1d1f;border:1px solid #d2d2d7}
table{border-collapse:collapse;width:100%}
th,td{border-bottom:1px solid #ececf0;padding:.45rem .55rem;text-align:left;
 font-size:13px;vertical-align:top}
th{background:#f6f6f8;font-size:11px;text-transform:uppercase;
 letter-spacing:.04em;color:#6a6a70}
code,pre{font-family:ui-monospace,SFMono-Regular,Menlo,monospace}
pre{background:#fafafa;border:1px solid #ececf0;border-radius:6px;
 padding:.65rem;overflow-x:auto;font-size:12px;margin:.5rem 0 0}
.tag{display:inline-block;padding:.12rem .5rem;border-radius:10px;
 font-size:11px;font-weight:700;white-space:nowrap}
.WT{background:#e8e8ed}.HET{background:#cfe6cf}.HOM{background:#b7dcb7}
.IND{background:#ffd9b3}.DON{background:#d6e4fb}.OTH{background:#ffd8d8}.FAIL{background:#eee;color:#888}
.err{background:#fff2f2;border:1px solid #ffc9c9;border-radius:8px;
 padding:.8rem;color:#8a1f1f}
.note{color:#6a6a70;font-size:12px}
details summary{cursor:pointer;font-weight:600;font-size:12px;color:#4a7fd4}
.row{display:flex;gap:.6rem;align-items:center;flex-wrap:wrap}
.pill{background:#f0f0f3;border-radius:20px;padding:.15rem .6rem;font-size:12px}
"""

JS = """
const d=document.getElementById('drop'),f=document.getElementById('files'),
      n=document.getElementById('count');
d.onclick=()=>f.click();
['dragenter','dragover'].forEach(e=>d.addEventListener(e,ev=>{
  ev.preventDefault();d.classList.add('on');}));
['dragleave','drop'].forEach(e=>d.addEventListener(e,ev=>{
  ev.preventDefault();d.classList.remove('on');}));
d.addEventListener('drop',ev=>{f.files=ev.dataTransfer.files;show();});
f.onchange=show;
function show(){n.textContent=f.files.length?
  f.files.length+' file(s) selected':'';}
document.getElementById('go').onclick=()=>{
  if(!f.files.length){alert('Select or drop at least one .ab1 file');return false;}
  document.getElementById('busy').style.display='block';};
"""

FORM = """
<!doctype html><meta charset=utf-8><title>Sanger clone screen</title>
<style>{css}</style><div class=wrap>
<h1>Sanger clone screen</h1>
<p class=sub>Reference straight from Ensembl; upload a whole plate of traces;
see only the clones that differ.</p>
{error}
<form class=card method=post enctype=multipart/form-data action="/screen">
  <div class=grid>
    <div><label>Gene symbol</label>
      <input type=text name=gene value="{gene}" placeholder="SLFN14"></div>
    <div><label>Amino acid number</label>
      <input type=number name=aa min=1 placeholder="219"></div>
    <div><label>Wild-type residue (optional)</label>
      <input type=text name=aa_ref maxlength=1 placeholder="K"></div>
    <div><label>Exon number (if no residue)</label>
      <input type=number name=exon min=1 value="{exon}" placeholder="4"></div>
    <div><label>Species</label>
      <input type=text name=species value="homo_sapiens"></div>
    <div><label>Intron flank (nt)</label>
      <input type=number name=flank value=300></div>
    <div><label>Transcript (optional)</label>
      <input type=text name=transcript placeholder="Ensembl canonical"></div>
    <div><label>Expected edit (optional)</label>
      <input type=text name=expect placeholder="p.K219N"></div>
    <div><label>Donor markers (optional)</label>
      <input type=text name=silent placeholder="exon+698A&gt;G,exon+703T&gt;A">
      </div>
  </div>
  <p class=note style="margin:.9rem 0 .3rem">
    Leave the gene blank and paste a reference instead, if you prefer:</p>
  <input type=text name=refseq placeholder="ACGT... (plain sequence or FASTA)">
  <hr style="border:0;border-top:1px solid #ececf0;margin:1.25rem 0">
  <label>Sanger files</label>
  <div class=drop id=drop>
    <strong>Drop .ab1 files here</strong><br>
    <span class=note>or click to choose &mdash; .ab1, .seq, .fasta, whole plate
    at once</span><br><span class=note id=count></span>
  </div>
  <input type=file id=files name=files multiple style=display:none
         accept=".ab1,.seq,.fa,.fasta,.fsa,.txt">
  <div class=grid style="margin-top:1rem">
    <div><label>Heterozygosity ratio</label>
      <input type=number step=0.05 min=0.05 max=0.9 name=het_ratio value=0.3></div>
    <div><label>Minimum Phred</label>
      <input type=number name=min_qual value=20></div>
    <div><label>Ignore read ends (nt)</label>
      <input type=number name=edge value=20></div>
  </div>
  <p class=row style="margin-top:1rem">
    <label style="text-transform:none;font-size:13px">
      <input type=checkbox name=only_different checked> Show only clones that
      differ from the reference</label></p>
  <p style="margin:1.2rem 0 0"><button id=go type=submit>Screen clones</button>
    <span class=note id=busy style="display:none;margin-left:.7rem">
    Fetching reference and aligning&hellip;</span></p>
</form>
<p class=note>Running locally on your machine. Nothing leaves it except the
Ensembl request for the reference sequence.</p>
</div><script>{js}</script>
"""


def tagclass(call):
    if call.startswith("TARGET") or call == "NO_ALIGNMENT":
        return "FAIL"
    if call.startswith("DONOR"):
        return "DON"
    if call == "WT":
        return "WT"
    if call.startswith("HET"):
        return "HET"
    if call.startswith("HOM"):
        return "HOM"
    if call == "INDEL":
        return "IND"
    if call == "NO_ALIGNMENT":
        return "FAIL"
    return "OTH"


def page(error=""):
    return FORM.format(css=CSS, js=JS, gene="", exon="",
                       error=f"<div class='card err'>{html.escape(error)}</div>"
                       if error else "")


@app.route("/")
def index():
    return Response(page(), mimetype="text/html")


@app.route("/screen", methods=["POST"])
def screen():
    uploads = [f for f in request.files.getlist("files") if f.filename]
    if not uploads:
        return Response(page("No Sanger files were uploaded."),
                        mimetype="text/html")
    tmp = tempfile.mkdtemp(prefix="sangerscreen_")
    try:
        # ---------------- reference: pasted, or fetched from Ensembl
        refseq = (request.form.get("refseq") or "").strip()
        gene = (request.form.get("gene") or "").strip()
        exonno = (request.form.get("exon") or "").strip()
        aano = (request.form.get("aa") or "").strip()
        refpath = os.path.join(tmp, "ref.fa")
        if refseq:
            if refseq.startswith(">"):
                open(refpath, "w").write(refseq + "\n")
            else:
                bases = "".join(c for c in refseq if c.isalpha())
                open(refpath, "w").write(">pasted_reference\n" + bases + "\n")
            label = "pasted reference"
        elif gene and (exonno or aano):
            feature, number = ("aa", int(aano)) if aano else ("exon", int(exonno))
            args = types.SimpleNamespace(
                gene=gene, feature=feature, number=number,
                aa_ref=(request.form.get("aa_ref") or "").strip() or None,
                transcript=(request.form.get("transcript") or "").strip() or None,
                species=request.form.get("species") or "homo_sapiens",
                flank=int(request.form.get("flank") or 300),
                tile=0, tile_overlap=50, out=refpath, tile_out=None,
                cache_dir=None, no_cache=False)
            ss.cmd_fetch_ref(args)
            label = (f"{gene} residue {number}" if feature == "aa"
                     else f"{gene} exon {number}")
        else:
            return Response(page("Give a gene symbol with either an exon "
                                 "number or an amino-acid number, or paste a "
                                 "reference sequence."),
                            mimetype="text/html")

        # ---------------- the uploaded traces
        readdir = os.path.join(tmp, "reads")
        os.makedirs(readdir)
        for up in uploads:
            name = os.path.basename(up.filename).replace(os.sep, "_")
            up.save(os.path.join(readdir, name))

        outdir = os.path.join(tmp, "out")
        sargs = types.SimpleNamespace(
            ref=refpath, sanger=[readdir],
            expect=(request.form.get("expect") or "").strip() or None,
            outdir=outdir,
            min_qual=int(request.form.get("min_qual") or 20),
            het_ratio=float(request.form.get("het_ratio") or 0.3),
            edge=int(request.form.get("edge") or 20),
            donor=None, silent=(request.form.get("silent") or "").strip()
                                 or None,
            min_score=200, trim_cutoff=0.01, no_trim=False,
            no_alignments=False,
            only_different=bool(request.form.get("only_different")))
        ss.cmd_screen(sargs)

        # ---------------- results page, built from the TSV the engine wrote
        rows, variants = [], {}
        stem = None
        for fn in sorted(os.listdir(outdir)):
            if fn.endswith("_screen.tsv"):
                stem = fn[:-len("_screen.tsv")]
                with open(os.path.join(outdir, fn)) as fh:
                    head = fh.readline()
                    for line in fh:
                        rows.append(line.rstrip("\n").split("\t"))
            elif fn.endswith("_variants.tsv"):
                with open(os.path.join(outdir, fn)) as fh:
                    fh.readline()
                    for line in fh:
                        p = line.rstrip("\n").split("\t")
                        variants.setdefault(p[0], []).append(p)

        buf = io.BytesIO()
        with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
            for fn in sorted(os.listdir(outdir)):
                z.write(os.path.join(outdir, fn), fn)
            z.write(refpath, f"{RUNDATE}_reference.fa")
        LAST["zip"] = buf.getvalue()
        LAST["name"] = f"{stem or RUNDATE}_sanger_screen.zip"

        out = [f"<!doctype html><meta charset=utf-8><title>Screen results</title>"
               f"<style>{CSS}</style><div class=wrap>",
               f"<h1>{html.escape(label)}</h1>",
               f"<p class=sub>{len(uploads)} file(s) uploaded &middot; "
               f"{len(rows)} clone(s) shown"
               + (" &middot; wild-type clones hidden"
                  if sargs.only_different else "")
               + (f" &middot; expecting {html.escape(sargs.expect)}"
                  if sargs.expect else "") + "</p>",
               "<p class=row><a href='/download'><button class=ghost>"
               "Download tables + reference (.zip)</button></a>"
               "<a href='/'><button class=ghost>New screen</button></a></p>"]
        if not rows:
            out.append("<div class=card>Every clone matches the reference. "
                       "Untick <em>show only clones that differ</em> to list "
                       "them anyway.</div>")
        else:
            out.append("<div class=card><table><tr><th>Clone</th><th>Call</th>"
                       "<th>Changes</th><th>Notes</th><th>Read</th></tr>")
            for r in rows:
                # tolerate the summary gaining columns over time
                name, call, changes, notes, rlen, orient, cov = r[:7]
                span = r[7] if len(r) > 8 else "-"
                out.append(
                    f"<tr><td><code>{html.escape(name)}</code></td>"
                    f"<td><span class='tag {tagclass(call)}'>{call}</span></td>"
                    f"<td><code>{html.escape(changes)}</code></td>"
                    f"<td>{html.escape(notes)}</td>"
                    f"<td class=note>{rlen} nt, {orient}, cov {cov}<br>"
                    f"ref {span}</td></tr>")
                vs = variants.get(name, [])
                if vs:
                    inner = ("<table><tr><th>Type</th><th>Ref pos</th>"
                             "<th>In exon</th><th>Change</th><th>Zygosity</th>"
                             "<th>2nd peak</th><th>Phred</th></tr>")
                    for v in vs:
                        inner += (f"<tr><td>{v[1]}</td><td>{v[2]}</td>"
                                  f"<td>{v[3]}</td><td><code>{html.escape(v[11])}"
                                  f"</code></td><td>{v[6]}</td>"
                                  f"<td>{html.escape(v[7])} {html.escape(v[8])}"
                                  f"</td><td>{v[9]}</td></tr>")
                    inner += "</table>"
                    out.append(f"<tr><td colspan=5><details><summary>"
                               f"{len(vs)} difference(s) in detail</summary>"
                               f"{inner}</details></td></tr>")
            out.append("</table></div>")
        out.append("<p class=note>Amber second-peak ratios above the threshold "
                   "are heterozygous calls; International Union of Pure and "
                   "Applied Chemistry (IUPAC) codes mark double peaks.</p>"
                   "</div>")
        return Response("\n".join(out), mimetype="text/html")
    except SystemExit as exc:
        return Response(page(str(exc)), mimetype="text/html")
    except Exception as exc:
        return Response(page(f"{type(exc).__name__}: {exc}"),
                        mimetype="text/html")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


@app.route("/download")
def download():
    if "zip" not in LAST:
        return Response(page("Nothing to download yet."), mimetype="text/html")
    return send_file(io.BytesIO(LAST["zip"]), mimetype="application/zip",
                     as_attachment=True, download_name=LAST["name"])


def free_port(host, first):
    """First port that is actually free, so a second copy still starts."""
    import socket
    for p in range(first, first + 20):
        with socket.socket() as s:
            try:
                s.bind((host, p))
                return p
            except OSError:
                continue
    return first


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--port", type=int, default=8711)
    ap.add_argument("--host", default="127.0.0.1")
    ap.add_argument("--no-browser", action="store_true",
                    help="do not open a browser window automatically")
    a = ap.parse_args()
    port = free_port(a.host, a.port)
    url = f"http://{a.host}:{port}"
    if not a.no_browser:
        import threading
        import webbrowser
        threading.Timer(1.2, lambda: webbrowser.open(url)).start()
    print("\n" + "=" * 58)
    print(f"  Sanger clone screen is running.")
    print(f"  If a browser window did not open, go to:  {url}")
    print(f"  Leave this window open while you work.")
    print(f"  Close it, or press Ctrl-C, when you are done.")
    print("=" * 58 + "\n")
    app.run(host=a.host, port=port, debug=False)
