"""Independent reduction using Cartesian vectors, Simpson quadrature and prefix counts."""

from pathlib import Path
import csv, json, math as m, copy, bisect


def data(n):
    with open("data/" + n + ".json") as f:
        return json.load(f)


def vector(r):
    a = m.radians(r["TARGET_RA"])
    d = m.radians(r["TARGET_DEC"])
    return (m.cos(d) * m.cos(a), m.cos(d) * m.sin(a), m.sin(d))


def profile(sp, w):
    points = []
    for c in "BR":
        for i, x in enumerate(sp[c + "_WAVELENGTH"][0]):
            if (x < 5780) != (c == "B"):
                continue
            if abs(x - w) < 155 and all(
                sp[c + "_IVAR"][j][i] > 0 and sp[c + "_MASK"][j][i] == 0 for j in [0, 1]
            ):
                points.append((x, *[y[i] for y in sp[c + "_FLUX"]]))

    def side(sign):
        p = [t for t in points if sign * (t[0] - w) > 95]
        return [sum(u) / len(u) for u in zip(*p)]

    lo, hi = side(-1), side(1)
    p = [t for t in points if abs(t[0] - w) < 68]
    mus = []
    flux = []
    blocks = []
    for j in (1, 2):
        slope = (hi[j] - lo[j]) / (hi[0] - lo[0])
        y = [t[j] - lo[j] - slope * (t[0] - lo[0]) for t in p]
        mus.append(m.fsum(t[0] * e for t, e in zip(p, y)) / sum(y))
        flux.append(sum(y) * 0.8)
        z = [sum(y[k : k + 10]) for k in range(0, len(y) - 9, 10)]
        blocks.append([q - sum(z) / len(z) for q in z])
    r = sum(x * y for x, y in zip(*blocks)) / (
        m.hypot(*blocks[0]) * m.hypot(*blocks[1])
    )
    return [*mus, flux[1] / flux[0], r]


def verify(c):
    d = c["d"]
    spec = c["s"]
    sky = c["t"]
    g = c["g"]
    h, om, vcut = c["par"]
    assert h > 0 and 0 < om < 1 and vcut > 0
    f = d["FIBERMAP"]
    r = d["REDSHIFTS"]
    for j, obj in enumerate(f):
        assert (
            obj["TARGETID"] == r[j]["TARGETID"]
            and r[j]["ZWARN"] == 0
            and r[j]["SPECTYPE"] == "QSO"
        )
        a = g[str(obj["REF_ID"])]
        assert (
            max(
                abs(float(a[key]) / float(a[key + "_error"]))
                for key in ("pmra", "pmdec", "parallax")
            )
            < 3
        )
        assert abs(float(a["ra"]) - obj["TARGET_RA"]) < 0.00005
    fg = c["fg"]["FIBERMAP"][0]
    for obj, bit in zip([*f, fg], (35, 35, 26), strict=True):
        assert obj["SCND_TARGET"] == 2**bit
    widths = [sky["selected"][str(obj["TARGETID"])][-1] for obj in f]
    assert m.dist(widths, [10093.08, 4023.06]) < 0.001
    assert round(widths[0] / widths[1], 2) == 2.51
    front, back = c["chen"]
    assert front[:2] == ["2857", "004420.78+062143.7"]
    assert front[13] == back[1] == "004421.68+062139.9"
    assert back[0] == "2855" and front[5] == "0.8029" and back[5] == "1.0470"
    for row, start, sigma in [(front, 7, "0.24"), (back, 6, "0.18")]:
        assert row[start : start + 6] == ["104.6", "", "", sigma, "", sigma]
    catalog = c["catalog"]
    assert (len(catalog), len(set(row[0] for row in catalog))) == (1842, 1820)
    center = vector(dict(TARGET_RA=11.09147, TARGET_DEC=6.36275))
    chords = []
    for _, *pair in catalog:
        for target, ra, dec in pair:
            assert int(target) not in [obj["TARGETID"] for obj in f]
            point = vector(dict(TARGET_RA=float(ra), TARGET_DEC=float(dec)))
            chords.append(m.dist(center, point))
    nearest = m.degrees(2 * m.asin(min(chords) / 2)) * 3600
    assert abs(nearest - 1296.33) < 0.005
    ex = d["EXP_FIBERMAP"]
    assert len({x["TARGETID"] for x in ex}) == 2
    assert all(
        a["EXPID"] != b["EXPID"] and a["FIBER"] != b["FIBER"]
        for a in ex
        for b in ex
        if a["TARGETID"] != b["TARGETID"]
    )
    x, y = map(vector, f)
    rad = 2 * m.atan2(m.dist(x, y), m.hypot(*(i + j for i, j in zip(x, y))))
    z1, z2 = [t["Z"] for t in r]
    z = (z1 + z2) * 0.5
    speed = 299792.458
    dv = 2 * speed * abs(z1 - z2) / (2 + z1 + z2)
    n = 4000
    distance = (
        speed
        * z
        / (3 * n * h * (1 + z))
        * sum(
            (1 if i in (0, n) else 2 + 2 * (i % 2))
            / m.sqrt(1 + om * ((1 + i * z / n) ** 3 - 1))
            for i in range(n + 1)
        )
    )
    result = [m.degrees(rad) * 3600, rad * distance * 1000, dv]
    assert m.dist(result, [14.416464, 116.701661, 436.645326]) < 0.00001
    lines = [
        profile(spec, 1908.73 * (1 + z)),
        profile(spec, 2798.75 * (1 + z)),
    ]
    for row, expected in zip(
        lines,
        [
            [3898.7193, 3898.7140, 0.84358, 0.87869],
            [5742.0459, 5739.4399, 1.43586, 0.31344],
        ],
    ):
        assert m.dist(row, expected) < 0.0002, row
    hist = sky["hist"]
    keys = sorted(map(int, hist))
    prefix = [0]
    for k in keys:
        prefix.append(prefix[-1] + hist[str(k)])
    total = prefix[-1]
    expected = []
    for v in (0, 437, vcut, 1500):
        count = 0
        for k in keys:
            a = (
                bisect.bisect_left(
                    keys, (k * (speed - v / 2) - 1000 * v) / (speed + v / 2)
                )
                if v
                else keys.index(k)
            )
            b = (
                bisect.bisect_right(
                    keys, (k * (speed + v / 2) + 1000 * v) / (speed - v / 2)
                )
                if v
                else a + 1
            )
            count += hist[str(k)] * (prefix[b] - prefix[a] - 1)
        expected.append(count * len(sky["edges"]) / total / (total - 1))
    assert m.dist(expected, [0.736587, 4.746800, 6.512584, 16.230696]) < 0.00001
    observed = sum(
        2 * speed * abs(a - b) / (2 + a + b) <= 437 for *_, a, b in sky["edges"]
    )
    assert observed == 196 and round(expected[1] / len(sky["edges"]), 5) == 0.00680
    return result, lines, expected, observed, nearest, widths


with open("data/DR1QP.csv") as stream:
    catalog = [
        (
            r["System"],
            *[(r["TARGETID_" + k], r["RA_" + k], r["DEC_" + k]) for k in "AB"],
        )
        for r in csv.DictReader(stream)
    ]
with open("data/gaia.csv") as f:
    original = dict(
        d=data("desi"),
        fg=data("foreground"),
        catalog=catalog,
        chen=[
            [v.strip() for v in row]
            for row in csv.reader(
                Path("data/chen23.tsv").read_text().splitlines(), delimiter="\t"
            )
            if row and row[0].strip().isdigit()
        ],
        s=data("spectra"),
        t=data("search"),
        g={r["source_id"]: r for r in csv.DictReader(f)},
        par=[70, 0.3, 600],
    )
print(verify(original))


def corrupt(c, k):
    d = c["d"]
    q = c["g"]["2556240117967056000"]
    s = c["s"]
    if k == 0:
        d["REDSHIFTS"][0]["Z"], d["REDSHIFTS"][1]["Z"] = 1.6, 1.1
    if k == 1:
        q["parallax"] = -12
    if k == 2:
        q["pmdec"] = 35
    if k == 3:
        d["FIBERMAP"][0]["TARGET_DEC"] += 0.01
    if k == 4:
        c["par"][0] = 0
    if k == 5:
        c["par"][1] = 0.7
    if k == 6:
        c["par"][2] = 60
    if k == 7:
        s["B_FLUX"][0] = [0.3 * x for x in s["B_FLUX"][1]]
    if k == 8:
        d["EXP_FIBERMAP"][0]["FIBER"] = 4186
    if k == 9:
        d["REDSHIFTS"][0]["ZWARN"] = 4
    if k == 10:
        d["REDSHIFTS"].reverse()
    if k == 11:
        c["t"]["edges"].clear()

    if k == 12:
        c["t"]["selected"]["39627935723815331"][-1] = 4000
    if k == 13:
        d["FIBERMAP"][1]["SCND_TARGET"] = 1
    if k == 14:
        c["fg"]["FIBERMAP"][0]["SCND_TARGET"] = 0
    if k == 15:
        c["chen"][0][0] = "2855"
    if k == 16:
        c["chen"][1][8] = "1.2"
    if k == 17:
        row = c["catalog"][0]
        c["catalog"][0] = (row[0], (row[1][0], "11.09", "6.36"), row[2])


for k in range(18):
    c = copy.deepcopy(original)
    corrupt(c, k)
    try:
        verify(c)
    except AssertionError:
        continue
    raise ValueError(k)
print("PASS 18 mutations rejected")
