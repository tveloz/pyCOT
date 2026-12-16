"""run_sweep.py -- analyze_model over the E. coli / Shigella / outgroup models
and a set of media, in parallel; records already written are skipped.

    python run_sweep.py [--media glc_aer glc_anaer ...] [--models ...] [--procs 4]
"""
import argparse
import os
import sys
import traceback
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OUT = os.path.join(HERE, "outputs", "records")

K12 = ["e_coli_core", "iJR904", "iAF1260", "iAF1260b", "iJO1366", "iML1515"]
STRAINS = ["iAPECO1_1312", "iB21_1397", "iBWG_1329", "iE2348C_1286", "iEC042_1314", "iEC1344_C",
           "iEC1349_Crooks", "iEC1356_Bl21DE3", "iEC1364_W", "iEC1368_DH5a", "iEC1372_W3110",
           "iEC55989_1330", "iECABU_c1320", "iECB_1328", "iECBD_1354", "iECD_1391", "iECDH10B_1368",
           "iECDH1ME8569_1439", "iECED1_1282", "iECH74115_1262", "iECIAI1_1343", "iECIAI39_1322",
           "iECNA114_1301", "iECO103_1326", "iECO111_1330", "iECO26_1355", "iECOK1_1307", "iECP_1309",
           "iECS88_1305", "iECSE_1348", "iECSF_1327", "iECSP_1301", "iECUMN_1333", "iECW_1372",
           "iECs_1301", "iEKO11_1354", "iETEC_1333", "iEcDH1_1363", "iEcE24377_1341", "iEcHS_1320",
           "iEcSMS35_1347", "iEcolC_1368", "iG2583_1286", "iLF82_1304", "iNRG857_1313",
           "iUMN146_1321", "iUMNK88_1353", "iUTI89_1310", "iWFL_1372", "iY75_1357", "iZ_1308",
           "ic_1306"]
SHIGELLA = ["iSBO_1134", "iSDY_1059", "iSFV_1184", "iSF_1195", "iSFxv_1172", "iSSON_1240",
            "iS_1188", "iSbBS512_1146"]
OUTGROUPS = ["STM_v1_0", "iYS1720", "iYL1228"]
ALL = K12 + STRAINS + SHIGELLA + OUTGROUPS
MEDIA = ["glc_aer", "glc_anaer", "rich_aer"]


def task(args):
    model, medium = args
    try:
        from analyze_model import analyze, summary_line
        return summary_line(analyze(model, medium, OUT))
    except Exception:
        return f"ERROR {model} {medium}: {traceback.format_exc()[-500:]}"


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--media", nargs="+", default=MEDIA)
    ap.add_argument("--models", nargs="+", default=ALL)
    ap.add_argument("--procs", type=int, default=4)
    a = ap.parse_args()
    tasks = [(m, med) for med in a.media for m in a.models
             if not os.path.exists(os.path.join(OUT, f"{m}__{med}.json"))]
    print(len(tasks), "runs", flush=True)
    with Pool(a.procs) as pool:
        for line in pool.imap_unordered(task, tasks):
            print(line, flush=True)
    print("done", flush=True)
