#!/usr/bin/env python3
"""读取 8 个斜入射 run（10°/20°/30°/40° × -250 V/-500 V）已保存的
DeconvAnalysis_t0.root（resolution 树），绘制双电压跨角度的位置与角度分辨率对比图。
"""

import os
import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)

BASE_DIR = "analysis_t_AIinit2/result/study/angle_scan"
OUT_PNG = os.path.join(BASE_DIR, "angle_voltage_resolution_summary_AIinit.png")
OUT_ROOT = os.path.join(BASE_DIR, "angle_voltage_resolution_summary_AIinit.root")

# (voltage_V, [(angle_deg, run_id), ...])
SERIES = [
    (250, [(10, 384), (20, 334), (30, 366), (40, 346)]),
    (500, [(10, 388), (20, 338), (30, 370), (40, 350)]),
]


def load_resolution(run_id):
    path = os.path.join(BASE_DIR, f"{run_id}t", "DeconvAnalysis_t0.root")
    if not os.path.exists(path):
        return None
    f = ROOT.TFile.Open(path, "READ")
    if not f or f.IsZombie():
        return None
    tr = f.Get("resolution")
    if not tr or tr.GetEntries() < 2:
        f.Close()
        return None
    out = {}
    for i in range(tr.GetEntries()):
        tr.GetEntry(i)
        out[int(tr.type)] = {
            "count": int(tr.count),
            "posGaus": float(tr.positionSigma) * 1e3,
            "posGausErr": float(tr.positionSigmaError) * 1e3,
            "posRMS": float(tr.positionRMS) * 1e3,
            "angGaus": float(tr.angleSigma),
            "angGausErr": float(tr.angleSigmaError),
            "angRMS": float(tr.angleRMS),
            "posValid": bool(tr.positionFitValid),
            "angValid": bool(tr.angleFitValid),
        }
    f.Close()
    return out


def make_graph(points, name, title, color, marker, line_style=1):
    g = ROOT.TGraphErrors(len(points))
    g.SetName(name)
    g.SetTitle(title)
    for idx, (x, y, ey) in enumerate(points):
        g.SetPoint(idx, x, y)
        g.SetPointError(idx, 0.0, ey)
    g.SetLineColor(color)
    g.SetMarkerColor(color)
    g.SetMarkerStyle(marker)
    g.SetMarkerSize(1.2)
    g.SetLineWidth(2)
    g.SetLineStyle(line_style)
    return g


def main():
    data = {}
    print("=== Angle x Voltage Resolution Summary ===")
    for volt, items in SERIES:
        for deg, run in items:
            res = load_resolution(run)
            data[(volt, deg)] = res
            if res is None:
                print(f"  {deg:2d} deg, -{volt} V (run{run}): MISSING/FAILED")
                continue
            for tp, dname in ((0, "X"), (1, "Y")):
                r = res[tp]
                print(
                    f"  {deg:2d} deg, -{volt} V (run{run}) {dname}: "
                    f"N={r['count']:4d} | "
                    f"posGaus={r['posGaus']:6.2f}+/-{r['posGausErr']:4.2f} um "
                    f"(RMS={r['posRMS']:6.2f} um) | "
                    f"angGaus={r['angGaus']:5.3f}+/-{r['angGausErr']:5.3f} deg "
                    f"(RMS={r['angRMS']:5.3f} deg)"
                )

    c = ROOT.TCanvas(
        "cAngleVoltageSummary",
        "Y-direction micro-TPC Resolution vs Incident Angle (-250 V vs -500 V)",
        1400,
        560,
    )
    c.Divide(2, 1)
    keep = []

    # 旋转轴为 X 轴，仅 Y 方向为斜入射角度扫描（X 始终为 0° 直入射，不按角度画曲线）。
    panels = [
        (1, 1, "Y", "pos", "Y Position Resolution vs Incident Angle;Incident angle [deg];Position resolution [#mum]", 40.0, 260.0),
        (2, 1, "Y", "ang", "Y Angle Resolution vs Incident Angle;Incident angle [deg];Angle resolution [deg]", 1.0, 5.8),
    ]

    styles = {
        (250, "gaus"): (ROOT.kBlue + 1, 20, 1, "-250 V Gaussian #sigma"),
        (250, "rms"):  (ROOT.kBlue + 1, 24, 2, "-250 V RMS"),
        (500, "gaus"): (ROOT.kRed + 1,  21, 1, "-500 V Gaussian #sigma"),
        (500, "rms"):  (ROOT.kRed + 1,  25, 2, "-500 V RMS"),
    }

    for pad_idx, tp, dname, qty, title, ymin, ymax in panels:
        c.cd(pad_idx)
        ROOT.gPad.SetGrid(1, 1)
        ROOT.gPad.SetLeftMargin(0.13)
        ROOT.gPad.SetRightMargin(0.04)

        frame = ROOT.TH1D(f"frame_{dname}_{qty}", title, 40, 5.0, 45.0)
        frame.SetDirectory(0)
        frame.GetYaxis().SetRangeUser(ymin, ymax)
        frame.Draw()
        keep.append(frame)

        leg = ROOT.TLegend(0.15, 0.72, 0.55, 0.89)
        leg.SetBorderSize(0)
        leg.SetFillStyle(0)
        leg.SetTextSize(0.032)
        keep.append(leg)

        for volt, items in SERIES:
            pts_gaus, pts_rms = [], []
            for deg, _ in items:
                res = data.get((volt, deg))
                if not res or tp not in res:
                    continue
                r = res[tp]
                if qty == "pos":
                    if r["posValid"]:
                        pts_gaus.append((deg, r["posGaus"], r["posGausErr"]))
                    pts_rms.append((deg, r["posRMS"], 0.0))
                else:
                    if r["angValid"]:
                        pts_gaus.append((deg, r["angGaus"], r["angGausErr"]))
                    pts_rms.append((deg, r["angRMS"], 0.0))

            for mode, pts in (("gaus", pts_gaus), ("rms", pts_rms)):
                if not pts:
                    continue
                color, marker, lstyle, label = styles[(volt, mode)]
                g = make_graph(pts, f"g_{dname}_{qty}_{volt}_{mode}", label, color, marker, lstyle)
                g.Draw("LP SAME")
                leg.AddEntry(g, label, "lp")
                keep.append(g)
        leg.Draw()

    c.SaveAs(OUT_PNG)
    fout = ROOT.TFile.Open(OUT_ROOT, "RECREATE")
    c.Write()
    for obj in keep:
        if isinstance(obj, ROOT.TGraphErrors):
            obj.Write()
    fout.Close()
    print(f"SAVED: {OUT_PNG} and {OUT_ROOT}")


if __name__ == "__main__":
    main()
