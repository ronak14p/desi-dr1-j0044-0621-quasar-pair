import urllib.request as u, hashlib, datetime, json, struct, math, os
from pathlib import Path

D = Path("data")
D.mkdir(exist_ok=True)
DIAG = D / "diagnostics"
DIAG.mkdir(exist_ok=True)
base = "https://data.desi.lbl.gov/public/dr1/"


def get(url, span=None):
    h = {} if span is None else {"Range": "bytes=%d-%d" % span}
    with u.urlopen(u.Request(url, headers=h), timeout=100) as f:
        if span:
            assert f.status == 206 and f.headers["Content-Range"].startswith(
                "bytes %d-%d/" % span
            )
        b = f.read()
    with open(D / "requests.jsonl", "a") as o:
        print(
            json.dumps(
                [
                    datetime.datetime.now().astimezone().isoformat(),
                    url,
                    h,
                    len(b),
                    hashlib.sha256(b).hexdigest(),
                ]
            ),
            file=o,
        )
    return b


def search():
    b = get(base + "vac/dr1/qmassiron/v1.7/VAC_BHmass_338_v1.7.fits")
    s = (b.index(b"END     ", 2880) // 2880 + 1) * 2880
    print(s)
    rows = [struct.unpack_from(">ddq6sq24d", b, s + 222 * i) for i in range(490648)]
    from collections import Counter

    selected = {r[2]: [r[0], r[1], r[5], r[25], r[26]] for r in rows if r[2] in ids}
    rows = list({r[2]: r[:10] for r in reversed(rows)}.values())
    rows.sort(key=lambda t: t[1])
    hist = Counter(round(r[5] * 1000) for r in rows)
    edges = []
    pairs = []
    for i, a in enumerate(rows):
        for j in range(i + 1, len(rows)):
            c = rows[j]
            if c[1] - a[1] > 15 / 3600:
                break

            sep = 3600 * math.hypot(
                (a[0] - c[0]) * math.cos(math.radians(a[1])), a[1] - c[1]
            )
            v = 299792.458 * abs(a[5] - c[5]) / (1 + (a[5] + c[5]) / 2)
            if 1 < sep <= 15:
                edges.append([a[2], c[2], sep, a[5], c[5]])
            if 1 < sep <= 15 and v < 1500:
                pairs.append(
                    [sep, v, *[[*r[:3], r[3].decode(), *r[4:]] for r in (a, c)]]
                )
    print(len(pairs))
    import csv

    j = get("https://raw.githubusercontent.com/astroliang/DESI_DR1_QP/main/DR1QP.csv")
    cat = list(csv.DictReader(j.decode().splitlines()))
    known = {int(r["TARGETID_" + x]) for r in cat for x in "AB"}
    (D / "DR1QP.csv").write_bytes(j)
    (D / "search.json").write_text(
        json.dumps(
            dict(
                hist=hist,
                edges=edges,
                selected=selected,
                jing_rows=len(cat),
                jing_systems=len({r["System"] for r in cat}),
                misses=[
                    p[:2]
                    for p in edges
                    if not set(p[:2]) & known
                    and 299792.458 * abs(p[3] - p[4]) / (1 + (p[3] + p[4]) / 2) < 1500
                ],
            )
        )
    )


import re


def header(b, i):
    h = {}
    while True:
        t = b[i : i + 80].decode()
        i += 80
        if t[:8].strip() == "END":
            break
        if t[8] == "=":
            h[t[:8].strip()] = t[10:].split("/")[0].strip().strip("'").strip()
    n = int(h["NAXIS"])
    size = (
        (
            abs(int(h["BITPIX"]))
            // 8
            * math.prod(int(h["NAXIS" + str(j + 1)]) for j in range(n))
        )
        if n
        else 0
    )
    return h, (i + 2879) // 2880 * 2880, (size + 2879) // 2880 * 2880


def table(b, i, h, ids=None):
    width = int(h["NAXIS1"])
    cols = {}
    k = 0
    for j in range(1, int(h["TFIELDS"]) + 1):
        n, t = re.fullmatch(r"(\d*)(.)", h["TFORM" + str(j)]).groups()
        fmt = ">" + n + dict(A="s", D="d", E="f", K="q", J="i", I="h", B="B", L="c")[t]
        cols[h["TTYPE" + str(j)]] = k, fmt
        k += struct.calcsize(fmt)
    assert k == width
    for row in range(int(h["NAXIS2"])):
        off = i + width * row
        if (
            ids is not None
            and struct.unpack_from(">q", b, off + cols["TARGETID"][0])[0] not in ids
        ):
            continue
        d = {"row": row}
        for name, (k, fmt) in cols.items():
            a = struct.unpack_from(fmt, b, off + k)[0]
            if isinstance(a, bytes):
                a = a.decode().strip("\x00 ")
            if isinstance(a, float) and not math.isfinite(a):
                a = None
            d[name] = a
        yield d


def url(p, kind):
    return (
        base
        + f"spectro/redux/iron/healpix/main/dark/{p // 100}/{p}/{kind}-main-dark-{p}.fits"
    )


def rr(p, ids):
    b = get(url(p, "redrock"))
    i = 0
    out = {}
    while i < len(b):
        h, i, l = header(b, i)
        if h.get("EXTNAME") in ["REDSHIFTS", "FIBERMAP", "EXP_FIBERMAP"]:
            out[h["EXTNAME"]] = list(table(b, i, h, ids))
        i += l
    return out


def spectra(p, ids):
    url0 = url(p, "coadd")
    i = 0
    spec = {}
    while True:
        block = get(url0, (i, i + 28799))
        h, start, l = header(block, 0)
        i += start
        name = h.get("EXTNAME", "")
        print(name, i, l)
        if name == "FIBERMAP":
            ix = {
                r["TARGETID"]: r["row"]
                for r in table(get(url0, (i, i + l - 1)), 0, h, ids)
            }
            assert len(ix) == 2
        if name.endswith(("_WAVELENGTH", "_FLUX", "_IVAR", "_MASK")):
            n = int(h["NAXIS1"])
            fmt = ">" + str(n) + {"-64": "d", "-32": "f", "32": "i"}[h["BITPIX"]]
            w = struct.calcsize(fmt)
            spec[name] = []
            for k in [0] if name.endswith("WAVELENGTH") else [ix[x] for x in ids]:
                off = i + w * k
                a = struct.unpack(fmt, get(url0, (off, off + w - 1)))
                spec[name].append([x + int(h.get("BZERO", 0)) for x in a])
        if name == "Z_MASK":
            break
        i += l
    (D / "spectra.json").write_text(
        json.dumps(spec, separators=(",", ":"), allow_nan=False)
    )


ids = [39627935723815356, 39627935723815331]
from urllib.parse import urlencode


def query(name, url1):
    try:
        data = get(url1)
        print(name, len(data), data[:140])
        if len(data) < 100000:
            (D / name).write_bytes(data)
    except Exception as e:
        print(name, e)
        with open(DIAG / "failures.jsonl", "a") as f:
            print(
                json.dumps(
                    [
                        datetime.datetime.now().astimezone().isoformat(),
                        name,
                        url1,
                        str(e),
                    ]
                ),
                file=f,
            )


def tap(name, root, sql):
    query(
        name,
        root
        + "/sync?"
        + urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=sql)),
    )


def ancillary():
    region = "1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',11.09147,6.36275,0.006))"
    tap(
        "gaia.csv",
        "https://gea.esac.esa.int/tap-server/tap",
        "SELECT source_id,ra,dec,parallax,parallax_error,pmra,pmra_error,pmdec,pmdec_error,ruwe,phot_g_mean_mag FROM gaiadr3.gaia_source WHERE "
        + region,
    )
    tap(
        "wise.csv",
        "https://irsa.ipac.caltech.edu/TAP",
        "SELECT designation,ra,dec,w1mpro,w2mpro,w1sigmpro,w2sigmpro FROM allwise_p3as_psd WHERE "
        + region,
    )


def legacy():
    b = get(
        "https://portal.nersc.gov/cfs/cosmo/data/legacysurvey/dr10/south/tractor/011/tractor-0111p062.fits"
    )
    h, i, l = header(b, 0)
    h, i, l = header(b, i + l)
    out = []
    for r in table(b, i, h):
        if math.hypot(r["ra"] - 11.09147, r["dec"] - 6.36275) < 0.009:
            out.append(
                {
                    k: r[k]
                    for k in "objid ra dec type flux_g flux_r flux_i flux_z flux_w1 flux_w2 shape_r maskbits".split()
                }
            )
    (D / "legacy.json").write_text(json.dumps(out, indent=1))


def more():
    region = "1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',11.09147,6.36275,0.006))"
    tap(
        "ned.csv",
        "https://ned.ipac.caltech.edu/tap",
        "SELECT prefname,ra,dec,prefphytype,z,n_crosref FROM NEDTAP.objdir WHERE "
        + region,
    )
    tap(
        "simbad_us.csv",
        "https://simbad.cfa.harvard.edu/simbad/sim-tap",
        "SELECT main_id,ra,dec,otype FROM basic WHERE " + region,
    )
    query(
        "vizier_us.tsv",
        "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?"
        + urlencode(
            {
                "-source": "VII/294,VII/289,I/355,VII/295",
                "-c": "11.09147 +6.36275",
                "-c.rs": "22",
            }
        ),
    )


catalogs = dict(
    lemon="J/MNRAS/520/3305",
    dr16q="VII/289",
    milliquas="VII/294",
    gaiaqso="I/356/qsocand",
    first="VIII/92",
    chandra="IX/57",
    hennawi="J/AJ/131/1",
    erosita="J/A+A/682/A34",
    vlass="J/ApJS/255/30",
    dawes="J/ApJS/269/61",
    chen="J/ApJ/925/162",
    qpq="J/ApJ/776/136",
    sdss="VII/289/dr16q",
    mq="VII/294/catalog",
    dqso="J/A+A/710/A180",
    chen23="J/ApJS/265/46",
    hennawi10="J/ApJ/719/1672",
    myers07="J/ApJ/658/99",
    myers08="J/ApJ/678/635",
    sqls="J/AJ/143/119",
    hwang="J/ApJ/888/73",
    gral="J/ApJ/921/42",
    catnorth="J/ApJS/271/54",
    lqac="J/A+A/683/A112",
    desidr1="V/161",
    richards="J/ApJS/219/39",
    assef="J/ApJS/234/23",
    hughes="J/A+A/668/A99",
    catglobe="J/ApJS/279/54",
    lusso="J/ApJ/860/41",
    prochaska="J/ApJ/762/L19",
    rakshit="J/ApJS/249/17",
    wu="J/other/RAA/23.B5006",
    euclid="II/388",
)


def audit():
    (D / "metadata").mkdir(exist_ok=True)

    def save(name, url, marker):
        body = get(url)
        if marker not in body or b"Error=" in body or b"OVERFLOW" in body:
            (DIAG / Path(name).name).write_bytes(body)
            raise ValueError(name)
        (D / name).write_bytes(body)
        return body

    save(
        "lenscat.csv",
        "https://raw.githubusercontent.com/lenscat/lenscat/main/lenscat/data/catalog.csv",
        b"RA [deg]",
    )
    save(
        "DR1QP.csv",
        "https://raw.githubusercontent.com/astroliang/DESI_DR1_QP/main/DR1QP.csv",
        b"TARGETID_A",
    )
    save(
        "targetmask.yaml",
        "https://raw.githubusercontent.com/desihub/desitarget/main/py/desitarget/data/targetmask.yaml",
        b"WISE_VAR_QSO",
    )
    sql = (
        "SELECT b.main_id,r.bibcode,r.title FROM basic AS b JOIN has_ref AS h ON b.oid=h.oidref "
        "JOIN ref AS r ON h.oidbibref=r.oidbib WHERE 1=CONTAINS(POINT('ICRS',b.ra,b.dec),"
        "CIRCLE('ICRS',11.09147,6.36275,0.006))"
    )
    save(
        "simbad_refs.csv",
        "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync?"
        + urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=sql)),
        b"2023ApJS..265...46C",
    )
    root = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?"
    errors = []
    for name, source in catalogs.items():
        try:
            params = {"-source": source, "-c": "11.09147 +6.36275", "-c.rs": "60"}
            body = save(name + ".tsv", root + urlencode(params), b"#RESOURCE")
            if b"#Table" not in body:
                save(
                    "metadata/" + name + ".tsv",
                    root + urlencode({"-source": source, "-out.max": "1"}),
                    b"#Table",
                )
        except Exception as e:
            errors.append((name, str(e)))
    if errors:
        raise RuntimeError(errors)


if __name__ == "__main__":
    import sys

    if sys.argv[1:] == ["--audit"]:
        audit()
        sys.exit()
    search()
    (D / "desi.json").write_text(json.dumps(rr(18163, ids), indent=1))
    (D / "foreground.json").write_text(
        json.dumps(rr(18163, [39627935723815280]), indent=1)
    )
    spectra(18163, ids)
    legacy()
    more()
    audit()
    ancillary()
