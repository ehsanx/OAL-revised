"""Build oal_rerun_arc.zip from this folder, with pre-flight checks.

    python tools/make_zip.py [--scratch] [output.zip]

On Windows run it from PowerShell or cmd with Rscript on PATH.
Checks before writing (any failure: NOT BUILT, exit 1, the old zip untouched):
  - provenance: the build is of a commit. Any file under this folder that differs
    from HEAD (git diff), or an untracked file it would ship, stops the build,
    unless --scratch is given (test builds only: BUILD-INFO.txt then says DIRTY).
  - every file to ship matches a pattern in SHIP; anything else stops the build
    (Rplots.pdf, *.log, *.out, *.err, *.rds, checkpoints/, a nested results/ or
    Rlib/, a new folder). To ship a new kind of file, add its pattern to SHIP.
  - the repository README and licence, setup_login.sh and the lqa source and
    licence are present. The lqa source matches the CRAN archive (LQA_MD5).
  - no shipped .sh/.sbatch/.R/.md/.txt/.py file contains a carriage return, except
    the vendored R/third_party/ files, kept as received (GLiDeR is CRLF; the
    checksums ignore carriage returns)
  - no shipped path contains whitespace or a backslash (MD5SUMS.txt lists paths raw)
  - local file links in the repository README resolve
  - every R file parses (Rscript must be on PATH)
Left out unchecked (and listed): the generated results/, Rlib/, logs/,
setup_records/, data/dgp/ and data/sim/; the top-level setup_record*.txt, *.log
BUILD-INFO.txt and MD5SUMS.txt (rebuilt here); dot-files and dot-directories (.git,
.Rproj.user, ...) except the top-level .gitattributes; __pycache__; *.zip.
The zip also carries BUILD-INFO.txt (the HEAD commit, the build time, and
"clean" or the --scratch DIRTY state; setup_login.sh prints it) and MD5SUMS.txt
(md5sum format, every other shipped file, paths relative to the package root),
which setup_login.sh checks with md5sum -c.
Paths in the zip are oal_rerun_arc/... with forward slashes; shell scripts get
mode 0755. The zip is written to a temporary file, reopened and checked (names,
modes, CRCs, MD5SUMS.txt against the stored bytes), then moved into place, and
its md5 is printed. That md5 identifies this build only: it cannot be reproduced
from git (file times are stored; a clean clone has GLiDeR with LF).
"""
import datetime, hashlib, os, re, subprocess, sys, time, zipfile
from collections import Counter

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REPO = os.path.dirname(ROOT)
TOP = "oal_rerun_arc"
ARGS = sys.argv[1:]
SCRATCH = "--scratch" in ARGS
ARGS = [a for a in ARGS if a != "--scratch"]
if len(ARGS) > 1 or any(a.startswith("-") for a in ARGS):
    sys.exit("usage: python tools/make_zip.py [--scratch] [output.zip]")
OUT = ARGS[0] if ARGS else os.path.join(os.path.dirname(ROOT), TOP + ".zip")
LEAVE_OUT = {"results", "Rlib", "logs", "setup_records", "data/dgp", "data/sim"}   # relative to ROOT
GENERATED = re.compile(r"MD5SUMS\.txt|BUILD-INFO\.txt|setup_record[^/]*\.txt|[^/]+\.log")   # top-level files
SUMS = "MD5SUMS.txt"
INFO = "BUILD-INFO.txt"
LQA, LQA_MD5 = "pkg/lqa_1.0-3.tar.gz", "cb854362a70b00a36bfd593fb40e85e4"
REQUIRED = ["setup_login.sh", LQA, "pkg/GPL-2.txt"]
BUNDLE_DOCS = ("README.md", "LICENSE")
SHIP = [r"setup_login\.sh", r"\.gitattributes",
        r"R/[^/]+\.R", r"R/methods/m_[a-z]+\.R", r"R/third_party/GLiDeR_Rfunctions\.txt",
        r"config/[^/]+\.R", r"data/anchor/[^/]+\.RData",
        re.escape(LQA), r"pkg/GPL-2\.txt",
        r"reference/original_scripts/[^/]+\.R", r"scripts/[^/]+\.R",
        r"slurm/[^/]+\.(?:sh|sbatch)", r"tests/[^/]+\.R", r"tools/[^/]+\.py"]
SHIP_RE = re.compile("|".join("(?:%s)" % p for p in SHIP))
TEXT_EXT = {".sh", ".sbatch", ".R", ".md", ".txt", ".py", ".gitattributes"}
VENDORED = "R/third_party/"
EXEC = (".sh", ".sbatch")


def md5(b):
    return hashlib.md5(b).hexdigest()


def source_path(rel):
    return os.path.join(REPO if rel in BUNDLE_DOCS else ROOT, rel)


def read(rel):
    with open(source_path(rel), "rb") as fh:
        return fh.read()


files, left_out, unexpected = [], [], []
for d, dirs, fs in os.walk(ROOT):
    rel_d = os.path.relpath(d, ROOT).replace(os.sep, "/")
    rel_d = "" if rel_d == "." else rel_d + "/"
    keep = []
    for x in sorted(dirs):
        if x.startswith(".") or x == "__pycache__" or rel_d + x in LEAVE_OUT:
            left_out.append(rel_d + x + "/")
        else:
            keep.append(x)
    dirs[:] = keep
    for f in sorted(fs):
        rel = rel_d + f
        if (f.startswith(".") and rel != ".gitattributes") or f.endswith(".zip") or GENERATED.fullmatch(rel):
            left_out.append(rel)
        elif SHIP_RE.fullmatch(rel):
            files.append(rel)
        else:
            unexpected.append(rel)
files.sort()

problems = ["not a file to ship (remove it, or add a pattern to SHIP): " + f for f in unexpected]


def git(*a):
    r = subprocess.run(["git", "-C", ROOT] + list(a), capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError("git %s: %s" % (" ".join(a), r.stderr.strip()))
    return r.stdout


try:   # provenance: which commit, and does the shipped tree equal it?
    head = git("rev-parse", "HEAD").strip()
    dirty = [x for x in git("diff", "--name-only", "--relative", "HEAD", "--", ".").splitlines() if x]
    dirty += [x for x in git("ls-files", "--others", "--exclude-standard", "--", ".").splitlines() if x in files]
    doc_specs = [":(top)" + name for name in BUNDLE_DOCS]
    dirty += git("diff", "--name-only", "HEAD", "--", *doc_specs).splitlines()
    tracked_docs = set(git("ls-files", "--full-name", "--", *doc_specs).splitlines())
    dirty += [name for name in BUNDLE_DOCS if name not in tracked_docs]
except (OSError, RuntimeError) as e:
    head, dirty = "unknown", ["(not a git checkout: %s)" % e]
if dirty and not SCRATCH:
    problems.append("uncommitted changes (commit first, or --scratch for a test build): " + ", ".join(sorted(set(dirty))))
problems += ["required file missing: " + f for f in REQUIRED if f not in files]
problems += ["required repository file missing: " + f for f in BUNDLE_DOCS if not os.path.isfile(source_path(f))]
if not os.path.isdir(os.path.dirname(os.path.abspath(OUT))):
    problems.append("output folder does not exist: " + os.path.dirname(os.path.abspath(OUT)))
if LQA in files and md5(read(LQA)) != LQA_MD5:
    problems.append("%s md5 %s, expected %s (the CRAN archive file)" % (LQA, md5(read(LQA)), LQA_MD5))
for rel in files:
    if re.search(r"[\s\\]", rel):
        problems.append("whitespace or backslash in a path (MD5SUMS.txt cannot list it): " + rel)
    ext = os.path.splitext(rel)[1] or os.path.basename(rel)
    if ext in TEXT_EXT and not rel.startswith(VENDORED) and b"\r" in read(rel):
        problems.append("carriage return in " + rel)

README_LINK = re.compile(r"\]\(([^)\s]+)\)")
readme = read("README.md").decode("utf-8") if os.path.isfile(source_path("README.md")) else ""
for link in README_LINK.findall(readme):
    if link.startswith(("https://", "http://", "#")):
        continue
    if not os.path.exists(os.path.join(REPO, link.split("#", 1)[0])):
        problems.append("broken link in repository README: " + link)

r_files = [f for f in files if f.endswith(".R")]
code = "fs <- commandArgs(TRUE); for (f in fs) invisible(parse(f)); cat(length(fs), 'R files parse\\n')"
res = subprocess.run(["Rscript", "-e", code] + r_files, cwd=ROOT, capture_output=True, text=True)
if res.returncode != 0:
    problems.append("R parse failure: " + res.stderr[-500:])
else:
    print(res.stdout.strip())

if left_out:
    print("left out: " + ", ".join(left_out))
if problems:
    print("NOT BUILT:\n  " + "\n  ".join(problems))
    sys.exit(1)

# MD5SUMS.txt: what md5sum -c reads from the package root (two spaces = text mode)
def bundle_link(match):
    link = match[1]
    if link.startswith(("https://", "http://", "#")) or link == "LICENSE":
        return match[0]
    rel, _, fragment = link.partition("#")
    archive_rel = rel.partition("/")[2]
    if rel.startswith("arc_rerun/") and archive_rel in files:
        target = archive_rel
    else:
        target = "https://github.com/ehsanx/OAL-revised/blob/v1.0.0/" + rel
    return "](" + target + ("#" + fragment if fragment else "") + ")"


data = {rel: read(rel) for rel in files}
data["README.md"] = README_LINK.sub(bundle_link, readme).encode("utf-8")
data["LICENSE"] = read("LICENSE")
data[INFO] = ("commit %s\nbuilt %s\nstate %s\n" % (
    head, datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
    "clean" if not dirty else "DIRTY (--scratch test build, %d uncommitted path(s); not for the paper run)" % len(set(dirty)))
).encode("ascii")
shipped = sorted(data)
sums = "".join("%s  %s\n" % (md5(data[rel]), rel) for rel in shipped).encode("ascii")
entries = sorted(shipped + [SUMS])


def mode_of(rel):
    return 0o755 if rel.endswith(EXEC) else 0o644


tmp = OUT + ".tmp"
with zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as z:
    for rel in entries:
        if rel in (SUMS, INFO):
            info = zipfile.ZipInfo(TOP + "/" + rel, time.localtime()[:6])
            body = sums if rel == SUMS else data[INFO]
        else:
            info = zipfile.ZipInfo.from_file(source_path(rel), TOP + "/" + rel)
            body = data[rel]
        info.create_system = 3          # Unix, so unzip honours the permission bits
        info.external_attr = (mode_of(rel) | 0o100000) << 16
        info.compress_type = zipfile.ZIP_DEFLATED
        z.writestr(info, body)

# reopen: names, forward slashes, modes, CRCs, and MD5SUMS.txt against the stored bytes
with zipfile.ZipFile(tmp) as z:
    infos, crc = z.infolist(), z.testzip()
    names = [i.filename for i in infos]
    bad = [n for n in names if "\\" in n or not n.startswith(TOP + "/")]
    bad += [i.filename for i in infos if (i.external_attr >> 16) & 0o777 != mode_of(i.filename)]
    if crc is None and not bad and names == [TOP + "/" + e for e in entries]:
        listed = {}
        for ln in z.read(TOP + "/" + SUMS).decode("ascii").splitlines():
            h, rel = ln.split("  ", 1)
            listed[rel] = h
        stored = {n[len(TOP) + 1:]: md5(z.read(n)) for n in names if n != TOP + "/" + SUMS}
        if listed != stored:
            bad.append(SUMS + " does not match the stored files")
if bad or crc is not None or names != [TOP + "/" + e for e in entries]:
    os.remove(tmp)
    print("NOT BUILT: the written zip failed its check: %s" % (bad or crc or "file list differs"))
    sys.exit(1)
os.replace(tmp, OUT)
per = Counter(e.split("/")[0] if "/" in e else "." for e in entries)
print("wrote %s (%d files: %s; %.1f MB)" % (OUT, len(entries), ", ".join("%s %d" % kv for kv in sorted(per.items())),
                                          os.path.getsize(OUT) / 1e6))
print("%s lists %d files; commit %s%s" % (SUMS, len(shipped), head, "" if not dirty else " + uncommitted changes (--scratch: DIRTY)"))
print("md5 of the zip (README step 0 compares the upload with it):")
with open(OUT, "rb") as fh:
    print("%s  %s  (commit %s%s)" % (md5(fh.read()), os.path.basename(OUT), head[:12], "" if not dirty else ", DIRTY"))
