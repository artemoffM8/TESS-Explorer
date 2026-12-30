"""Rebuild the small input data from the original TESS Explorer study."""
from pathlib import Path
import csv, json, sys

HERE=Path(__file__).resolve().parent
S=Path(sys.argv[1]) if len(sys.argv)>1 else HERE.parents[1]/"study"

def read(name):
    with (S/(name+".csv")).open() as f:
        return list(csv.DictReader(f))

def subset(row,keys):
    return {k:float(row[k]) for k in keys.split()}

def build():
    profiles={}
    for row in read("results/profile"):
        key=row["name"] if row["mode"]=="base" else "clean_"+row["name"]
        if key in {"best","free","year","clean_free","clean_year"}:
            assert row["success"]=="True"
            profiles[key]=subset(row,"period e peri omega K12 K3 K1 g_primary ep_in p_in")
    profiles["best"]["K2"]=float(next(r["K2"] for r in read("results/example") if r["name"]=="best"))
    target=read("input/pair")[0]
    assert target["source_id"]=="5776922950917344640"
    params=json.loads((S/"refit/spectra/parameters.json").read_text())["params"]
    data=dict(ra_deg=float(target["ra"]),dec_deg=float(target["dec"]),
              params=subset(params,"period p_fit t0_fit"),profiles=profiles)
    (HERE/"models.json").write_text(json.dumps(data,indent=2)+"\n")
    with (HERE/"velocities.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames="btjd phase clean block v12 v3".split(),extrasaction="ignore",lineterminator="\n")
        w.writeheader()
        w.writerows(read("refit/spectra/blind_velocities"))

if __name__=="__main__":
    build()
