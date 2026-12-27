from phot import K, Path, SkyCoord, T, Time, fits, np, project, samples, table, write


def stars():
    rows = []
    for line in Path("region.tsv").read_text().splitlines():
        a = [v.strip() for v in line.split("\t")]
        if not a[0].isdigit():
            continue
        sid, ra, dec, g, color, pmra, pmdec, ruwe = a
        rows.append(
            {
                "source_id": sid,
                "ra": float(ra),
                "dec": float(dec),
                "phot_g_mean_mag": float(g or 99),
                "bp_rp": float(color or 99),
                "pmra": pmra,
                "pmdec": pmdec,
                "ref_epoch": 2016.0,
                "ruwe": float(ruwe or 99),
            }
        )
    sky = SkyCoord([r["ra"] for r in rows], [r["dec"] for r in rows], unit="deg")
    mag = np.array([r["phot_g_mean_mag"] for r in rows])
    sep = sky.separation(T).arcsec
    excluded = {r["Gaia_DR3_id"] for r in table("targets.csv")}
    use = []
    for i, q in enumerate(rows):
        if (
            13.5 <= mag[i] <= 16.6
            and sep[i] < 440
            and 0.5 <= q["bp_rp"] <= 2.1
            and q["ruwe"] < 1.4
            and q["source_id"] not in excluded
        ):
            rad = sky[i].separation(sky).arcsec
            if not np.any((rad < 16.8) & (rad > 0.01) & (mag < mag[i] + 3)):
                use.append(q)
    return use


def wide():
    ref = table("region.csv")
    if Path("region.tsv").exists():
        assert [r["source_id"] for r in stars()] == [r["source_id"] for r in ref]
    print("preselected", len(ref))
    rows = []
    for p in sorted(Path("raw").glob("*.fits")):
        exp = int(p.stem[13:21])
        img, h = fits.getdata(p, header=True)
        xy = project(ref, h, Time(h["UTC"], scale="utc", location=K))
        for q, (x, y) in zip(ref, xy, strict=True):
            d = samples(img, x, y)
            if d is None:
                continue
            rows.append(
                dict(
                    exp=exp,
                    sid=q["source_id"],
                    G=q["phot_g_mean_mag"],
                    color=q["bp_rp"],
                    x=x,
                    y=y,
                    **d,
                )
            )
    write("widefield.csv", rows)


if __name__ == "__main__":
    wide()
