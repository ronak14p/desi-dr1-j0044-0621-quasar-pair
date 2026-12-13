import math as m, json, csv, statistics as st, copy
from pathlib import Path
import hashlib, re

D = Path("data")


def load(k):
    return json.loads((D / (k + ".json")).read_text())


def read():
    d = load("desi")
    gaia = {
        int(r["source_id"]): r
        for r in csv.DictReader((D / "gaia.csv").read_text().splitlines())
    }
    return [
        d,
        load("spectra"),
        [gaia[f["REF_ID"]] for f in d["FIBERMAP"]],
        load("search"),
        70,
        0.3,
        600,
        load("foreground"),
        (D / "chen23.tsv").read_text(),
        list(csv.DictReader((D / "DR1QP.csv").read_text().splitlines())),
    ]


C = 299792.458


def measure(s, arm, rest, scale, inner=95):
    w = s[arm + "_WAVELENGTH"][0]
    f = s[arm + "_FLUX"]
    iv = s[arm + "_IVAR"]
    mask = s[arm + "_MASK"]
    x = [t - rest * scale for t in w]
    good = [
        i
        for i, t in enumerate(x)
        if abs(t) < inner + 60
        and all(not mask[j][i] and iv[j][i] > 0 for j in range(2))
    ]
    bins = [
        [i for i in good if a < x[i] < b]
        for a, b in [(-inner - 60, -inner), (inner, inner + 60), (-68, 68)]
    ]
    l, r, g = bins

    def avg(y, k):
        return st.mean(y[i] for i in k)

    h = [(x[i] - avg(x, l)) / (avg(x, r) - avg(x, l)) for i in g]
    results = []
    profiles = []
    for y, v in zip(f, iv):
        a, b = avg(y, l), avg(y, r)
        p = [y[i] - a * (1 - u) - b * u for i, u in zip(g, h)]
        total = sum(p)
        mu = sum(x[i] * q for i, q in zip(g, p)) / total

        def error(weights):
            var = sum(q * q / v[i] for q, i in zip(weights, g))
            for k, t in [(l, [1 - u for u in h]), (r, h)]:
                var += (sum(q * u for q, u in zip(weights, t)) / len(k)) ** 2 * sum(
                    1 / v[i] for i in k
                )
            return m.sqrt(var)

        results.append(
            [
                rest * scale + mu,
                error([(x[i] - mu) / total for i in g]),
                total * 0.8,
                error([1] * len(g)) * 0.8,
                total * 0.8 / ((a + b) / 2) / scale,
            ]
        )
        profiles.append([st.mean(p[i : i + 10]) for i in range(0, len(p) - 9, 10)])
    a, b = results
    return (
        results,
        b[2] / a[2],
        st.correlation(*profiles),
        C * (a[0] - b[0]) / st.mean([a[0], b[0]]),
        C * m.hypot(a[1], b[1]) / st.mean([a[0], b[0]]),
    )


def sep(ra, dec):
    d0, d, dr = map(m.radians, (6.36275, dec, ra - 11.09147))
    return 7200 * m.degrees(
        m.asin(
            m.sqrt(m.sin((d - d0) / 2) ** 2 + m.cos(d0) * m.cos(d) * m.sin(dr / 2) ** 2)
        )
    )


def check(d, s, g, t, H, O, limit, foreground, chen, jing):
    assert H > 0 and 0 < O < 1 and limit > 0
    a, b = d["FIBERMAP"]
    u, v = d["REDSHIFTS"]
    assert [a["TARGETID"], b["TARGETID"]] == [39627935723815356, 39627935723815331]
    for f, z, q in zip([a, b], [u, v], g):
        assert (
            z["TARGETID"] == f["TARGETID"]
            and z["SPECTYPE"] == "QSO"
            and z["ZWARN"] == 0
            and f["MORPHTYPE"] == "PSF"
        )
        assert (
            int(q["source_id"]) == f["REF_ID"]
            and m.hypot(
                float(q["ra"]) - f["TARGET_RA"], float(q["dec"]) - f["TARGET_DEC"]
            )
            < 0.2 / 3600
        )
        assert all(
            abs(float(q[k])) < 3 * float(q[k + "_error"])
            for k in ("parallax", "pmra", "pmdec")
        )
    for key in ["EXPID", "FIBER"]:
        sets = [
            {r[key] for r in d["EXP_FIBERMAP"] if r["TARGETID"] == f["TARGETID"]}
            for f in (a, b)
        ]
        assert all(sets) and not sets[0] & sets[1]
    assert [f["SCND_TARGET"] for f in (a, b, foreground["FIBERMAP"][0])] == [
        1 << 35,
        1 << 35,
        1 << 26,
    ]
    vac = [t["selected"][str(f["TARGETID"])][3:] for f in (a, b)]
    assert vac == [[4.42, 10093.08], [3.88, 4023.06]]
    assert round(vac[0][1] / vac[1][1], 2) == 2.51
    tables = chen.split("#Table")[1:]
    assert len(tables) == 2
    for table, num, err in zip(tables, ("2857", "2855"), ("0.24", "0.18")):
        lines = table[table.index("\nPair\t") + 1 :].splitlines()
        row = dict(
            zip(lines[0].split("\t"), map(str.strip, lines[3].split("\t")), strict=True)
        )
        assert (
            row["Pair"] == num
            and row["Dist"] == "104.6"
            and row["bSDSS"] == "004421.68+062139.9"
        )
        if num == "2857":
            assert row["fSDSS"] == "004420.78+062143.7" and row["zEm"] == "0.8029"
        else:
            assert row["zEm"] == "1.0470"
        assert not row["zAbs"] and all(
            not row[k] and row["e_" + k] == err for k in ("EW2798", "EW2803")
        )
    assert (
        len(jing) == t["jing_rows"] == 1842
        and len({r["System"] for r in jing}) == t["jing_systems"] == 1820
    )
    assert not {int(r["TARGETID_" + k]) for r in jing for k in "AB"} & {
        a["TARGETID"],
        b["TARGETID"],
    }
    assert max(float(r["rp_z" + k]) for r in jing for k in "AB") <= 110
    nearest = min(
        sep(float(r["RA_" + k]), float(r["DEC_" + k])) for r in jing for k in "AB"
    )
    assert round(nearest, 2) == 1296.33
    x, y = map(m.radians, [a["TARGET_DEC"], b["TARGET_DEC"]])
    da = m.radians(b["TARGET_RA"] - a["TARGET_RA"])
    theta = 2 * m.asin(
        m.sqrt(m.sin((x - y) / 2) ** 2 + m.cos(x) * m.cos(y) * m.sin(da / 2) ** 2)
    )
    pa = m.degrees(m.atan2(m.sin(da), m.cos(x) * m.tan(y) - m.sin(x) * m.cos(da)))
    z = (u["Z"] + v["Z"]) / 2
    dv = C * abs(u["Z"] - v["Z"]) / (1 + z)
    err = C * m.hypot((1 + v["Z"]) * u["ZERR"], (1 + u["Z"]) * v["ZERR"]) / (1 + z) ** 2
    n = 20000

    def angular(z, H=H, O=O):
        return (
            C
            / H
            * z
            / n
            * sum((1 - O + O * (1 + z * (i + 0.5) / n) ** 3) ** -0.5 for i in range(n))
            / (1 + z)
        )

    da = angular(z)
    planck = theta * angular(z, 67.4, 0.315) * 1000
    assert round(planck, 2) == 120.11 and round(theta * da * 1000, 2) == 116.70
    direct = []
    for j, r in enumerate((u, v)):
        scale = 1 + r["Z"]
        lam = 3000 * scale
        flux = st.mean(
            s["R_FLUX"][j][i]
            for i, w in enumerate(s["R_WAVELENGTH"][0])
            if abs(w - lam) < 50 and not s["R_MASK"][j][i] and s["R_IVAR"][j][i] > 0
        )
        dl = angular(r["Z"]) * scale**2 * 3.08567758e24
        direct.append(4 * m.pi * dl**2 * lam * flux * 1e-61)
    assert [round(q, 2) for q in direct] == [12.81, 7.43]
    assert 115 < theta * da * 1000 < 120 and dv < limit and 1.048 < z < 1.049
    for key in ("WAVELENGTH", "FLUX", "IVAR", "MASK"):
        s["M_" + key] = [
            left[:2725] + right[25:]
            for left, right in zip(s["B_" + key], s["R_" + key])
        ]
    lines = [measure(s, "B", 1908.73, 1 + z), measure(s, "M", 2798.75, 1 + z)]
    assert all(0.2 < r[1] < 2 and 0.1 < r[2] < 0.99999 for r in lines)
    hist = {int(k): v for k, v in t["hist"].items()}
    N = sum(hist.values())
    assert (
        N == 488504
        and len(t["edges"]) == 698
        and [b["TARGETID"], a["TARGETID"]] in t["misses"]
    )
    null = []
    for cut in (0, 437, limit, 1500):
        p = sum(
            n * (m0 - (i == j))
            for i, n in hist.items()
            for j, m0 in hist.items()
            if C * abs(i - j) <= (1000 + (i + j) / 2) * cut
        ) / (N * (N - 1))
        obs = sum(
            C * abs(i - j) <= cut * (1 + (i + j) / 2) for _, _, _, i, j in t["edges"]
        )
        null.append((cut, p, p * len(t["edges"]), obs))
    assert (
        round(null[1][2], 3) == 4.747
        and null[1][3] == 196
        and round(null[1][1], 5) == 0.00680
    ), null
    assert round(null[2][2], 3) == 6.513 and null[2][3] == 224
    return (
        dict(nearest=nearest, planck=planck, vac=vac, direct=direct),
        m.degrees(theta) * 3600,
        pa % 360,
        da,
        theta * da * 1000,
        dv,
        err,
        lines,
        null,
    )


def run():
    hashes = {
        json.loads(line)[-1]
        for ledger in D.glob("*requests.jsonl")
        for line in ledger.read_text().splitlines()
    }
    raw = [
        p
        for p in D.rglob("*")
        if p.suffix in {".tsv", ".csv", ".yaml"} and "diagnostics" not in p.parts
    ]
    for path in raw:
        assert hashlib.sha256(path.read_bytes()).hexdigest() in hashes, path
    print("Raw responses matched retrieval hashes", len(raw))
    mask = (D / "targetmask.yaml").read_text()
    for label, bit in [("WISE_VAR_QSO", 35), ("PSF_OUT_DARK", 26)]:
        assert re.search(r"\[" + label + r",\s+" + str(bit) + ",", mask)
    refs = list(csv.DictReader((D / "simbad_refs.csv").read_text().splitlines()))
    for name, count in [
        ("SDSS J004421.68+062139.9", 7),
        ("SDSS J004420.78+062143.7", 3),
    ]:
        codes = [r["bibcode"] for r in refs if r["main_id"] == name]
        assert len(codes) == count and "2023ApJS..265...46C" in codes
    sdss = next(
        row
        for row in (D / "rakshit.tsv").read_text().splitlines()
        if row.startswith("004421.68+062139.9")
    )
    assert round(10 ** (float(sdss.split("\t")[5]) - 44), 2) == 7.09
    args = read()
    print(check(*args))
    d, s, g, t, *_ = args
    scale = 1 + st.mean(r["Z"] for r in d["REDSHIFTS"])
    fgscale = 1 + args[7]["REDSHIFTS"][0]["Z"]
    legacy = {r["objid"]: r for r in load("legacy")}
    ratios = [
        round(legacy[423]["flux_" + k] / legacy[449]["flux_" + k], 3) for k in "griz"
    ]
    assert ratios == [0.804, 0.938, 1.202, 1.001], ratios
    assert [round(float(r["phot_g_mean_mag"]), 3) for r in g] == [20.365, 20.254]
    with (D / "lenscat.csv").open() as stream:
        lenses = [
            sep(float(r["RA [deg]"]), float(r["DEC [deg]"]))
            for r in csv.DictReader(stream)
        ]
    assert len(lenses) == 32838 and round(min(lenses), 2) == 1576.43
    print("Legacy", ratios, "lenscat", len(lenses), min(lenses))
    for n in (80, 95, 110, 125):
        print(
            "sideband",
            n,
            [
                measure(s, c, w, scale, n)[1]
                for c, w in [("B", 1908.73), ("M", 2798.75)]
            ],
        )

    def meanflux(arm, l, j):
        return st.mean(
            f
            for i, f in enumerate(s[arm + "_FLUX"][j])
            if abs(s[arm + "_WAVELENGTH"][0][i] - l) < 100
            and all(
                not s[arm + "_MASK"][k][i] and s[arm + "_IVAR"][k][i] > 0
                for k in (0, 1)
            )
        )

    for arm, l in [("B", 4100), ("B", 5300), ("R", 6800), ("Z", 8800)]:
        ratio = meanflux(arm, l, 1) / meanflux(arm, l, 0)
        assert (
            round(ratio, 3) == {4100: 0.514, 5300: 0.554, 6800: 0.570, 8800: 0.713}[l]
        )
        print(l, ratio)
    fg = load("foreground")["FIBERMAP"][0]
    for f in d["FIBERMAP"]:
        dist = (
            m.hypot(
                (f["TARGET_RA"] - fg["TARGET_RA"]) * m.cos(m.radians(f["TARGET_DEC"])),
                f["TARGET_DEC"] - fg["TARGET_DEC"],
            )
            * 3600
        )
        print(
            "foreground arcsec, Lbol",
            dist,
            t["selected"][str(f["TARGETID"])][3] * 5.15e44,
        )
    for j in (0, 1):
        for rest in [2796.35, 2803.53]:
            center = rest * fgscale
            ix = [
                i
                for i, x in enumerate(s["B_WAVELENGTH"][0])
                if not s["B_MASK"][j][i]
                and s["B_IVAR"][j][i] > 0
                and abs(x - center) < 35
            ]
            side = [i for i in ix if abs(s["B_WAVELENGTH"][0][i] - center) > 20]
            line = [i for i in ix if abs(s["B_WAVELENGTH"][0][i] - center) < 3]
            y = s["B_FLUX"][j]
            v = s["B_IVAR"][j]
            cont = st.mean(y[i] for i in side)
            ew = 0.8 * sum(1 - y[i] / cont for i in line) / fgscale
            err = (
                0.8
                * m.sqrt(
                    sum(1 / v[i] for i in line)
                    + (sum(y[i] for i in line) / cont / len(side)) ** 2
                    * sum(1 / v[i] for i in side)
                )
                / cont
                / fgscale
            )
            print("foreground MgII fixed-window W0", j, rest, ew, err)
    tests = [
        'a[0]["REDSHIFTS"].reverse()',
        'a[0]["REDSHIFTS"][0]["Z"]+=.1',
        'a[0]["FIBERMAP"][0]["TARGET_RA"]+=.005',
        'a[0]["REDSHIFTS"][0]["ZWARN"]=1',
        'a[0]["REDSHIFTS"][1]["SPECTYPE"]="STAR"',
        'a[2][1]["pmra"]=30',
        'a[2][0]["parallax"]=20',
        "a[4]=67",
        "a[5]=1.3",
        "a[6]=2000",
        'a[1]["B_FLUX"][1]=a[1]["B_FLUX"][0][:]',
        'a[0]["EXP_FIBERMAP"][0]["EXPID"]=a[0]["EXP_FIBERMAP"][1]["EXPID"]',
        'a[3]["edges"].pop()',
        'a[3]["selected"]["39627935723815356"][4]=4000',
        'a[0]["FIBERMAP"][0]["SCND_TARGET"]=0',
        'a[7]["FIBERMAP"][0]["SCND_TARGET"]=0',
        'a[8]=a[8].replace("2857","2875")',
        'a[8]=a[8].replace("104.6","104.8")',
        'a[9][0].update(RA_A="11.09", DEC_A="6.36")',
    ]
    for test in tests:
        a = copy.deepcopy(args)
        exec(test)
        try:
            check(*a)
        except AssertionError:
            continue
        raise RuntimeError(test)
    print("PASS", len(tests), "mutations rejected")


if __name__ == "__main__":
    run()
