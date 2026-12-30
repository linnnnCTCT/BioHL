"""Export only the three frozen histories and the published historical comparator."""
from shared import PINS, W, ROOT, XLSX, sha
import subprocess
import os

UPSTREAM = os.environ.get("BIOHL_HISTORICAL_REPO")
HISTORY = "https://github.com/KaplanLab/NucleosomeModel.git"
DATA = "https://ars.els-cdn.com/content/image/1-s2.0-S2589004220300079-mmc2.xlsx"


def run(*args):
    subprocess.run(args, check=True)


if __name__ == "__main__":
    assert not any((W/k).exists() for k in PINS), "Use a fresh local checkout for each reproduction"
    if not UPSTREAM:
        raise SystemExit("Set BIOHL_HISTORICAL_REPO to the authorized historical Git checkout")
    run("git","fetch","--no-tags",UPSTREAM,*(PINS[k] for k in "SAB"))
    for k in "SAB":
        (W/k).mkdir()
        archive = subprocess.check_output(["git","archive",PINS[k]],cwd=ROOT)
        subprocess.run(["tar","-xf","-"],input=archive,check=True,cwd=W/k)
    run("git","init","-q",W/"H")
    run("git","-C",W/"H","fetch","--no-tags",HISTORY,PINS["H"])
    run("git","-C",W/"H","checkout","-q","--detach",PINS["H"])
    run("curl","-fsSL","--retry","3",DATA,"-o",W/"S1.xlsx")
    assert sha(W/"S1.xlsx")==XLSX
