#include <iostream>
#include <string>

#include <TFile.h>
#include <TCanvas.h>
#include <TGraph.h>
#include <TAxis.h>
#include <TLegend.h>
#include <TStyle.h>
#include <TGraphErrors.h>
#include <TMultiGraph.h>
#include <TF1.h>
#include <TLine.h>

using namespace std;

void curve_sigmadut()
{
    TCanvas *c1 = new TCanvas("c1", "c1", 1800, 500);
    c1->Divide(2, 1);

    TMultiGraph *mg_FBK = new TMultiGraph();
    TMultiGraph *mg_HPK = new TMultiGraph();
    TMultiGraph *mg_TOT = new TMultiGraph();

    TLegend *leg_FBK = new TLegend(0.57, 0.75, 0.9, 0.9);
    TLegend *leg_FBK_line = new TLegend(0.57, 0.65, 0.9, 0.75);
    TLegend *leg_HPK = new TLegend(0.57, 0.75, 0.9, 0.9);
    TLegend *leg_HPK_line = new TLegend(0.57, 0.65, 0.9, 0.75);
    TLegend *leg_TOT = new TLegend(0.65, 0.7, 0.9, 0.9);
    TLegend *leg_TOT_line = new TLegend(0.65, 0.6, 0.9, 0.7);
    TLegend *leg_FBK_point = new TLegend(0.11, 0.83, 0.38, 0.89);
    TLegend *leg_HPK_point = new TLegend(0.11, 0.83, 0.38, 0.89);
    TLegend *leg_TOT_point = new TLegend(0.11, 0.83, 0.28, 0.89);

    vector<int> runs_FBK = {5, 8, 7};
    vector<int> runs_HPK = {1, 9, 11};

   vector<string> fluences = {"New", "1e15", "15e15"};
   vector<string> fluenceprint = {"0", "1e15", "15e15"};
   vector<int> colorsFBK = {kGreen+3, kBlue, kRed+1};
   vector<int> colorsHPK = {kSpring-1, kAzure+1, kOrange+7};

   double VmaxFBK = 0, VmaxHPK = 0, VmaxTOT = 0;

   vector<double> ypoint = {76, 110, 110};

    for(int i=0;i<3;i++)
    {
        int fluenceindex = i;
        TFile *inputFileFBK = new TFile(("Risultati/FBK_Run" + to_string(runs_FBK[i]) + "_" + fluences[fluenceindex] + ".root").c_str(), "READ");
        TFile *inputFileHPK = new TFile(("Risultati/HPK_Run" + to_string(runs_HPK[i]) + "_" + fluences[fluenceindex] + ".root").c_str(), "READ");

        TGraphErrors *grFBK = (TGraphErrors*)inputFileFBK->Get("gSigma20DUT");
        grFBK->SetMarkerStyle(20);
        grFBK->SetName(("gSigma20DUT_Run" + to_string(runs_FBK[i]) + "_FBK").c_str());
        grFBK->SetMarkerColor(colorsFBK[fluenceindex]);
        grFBK->SetLineColor(colorsFBK[fluenceindex]);
        mg_FBK->Add(grFBK,"PL");
        mg_TOT->Add(grFBK,"PL");

        TGraphErrors *grHPK = (TGraphErrors*)inputFileHPK->Get("gSigma20DUT");
        grHPK->SetMarkerStyle(34);
        grHPK->SetName(("gSigma20DUT_Run" + to_string(runs_HPK[i]) + "_HPK").c_str());
        grHPK->SetMarkerColor(colorsHPK[fluenceindex]);
        grHPK->SetLineColor(colorsHPK[fluenceindex]);
        mg_HPK->Add(grHPK,"PL");
        mg_TOT->Add(grHPK,"PL");

        TF1 *fitFBK = (TF1*)inputFileFBK->Get("fCharge");
        fitFBK->SetName(("fCharge_Run" + to_string(runs_FBK[i]) + "_FBK").c_str());
        TF1 *fitHPK = (TF1*)inputFileHPK->Get("fCharge");
        fitHPK->SetName(("fCharge_Run" + to_string(runs_HPK[i]) + "_HPK").c_str());

        double Qref = fluenceindex == 0 ? 15. : 8.;
        double VopFBK = fitFBK->GetX(Qref, 35, 1200);
        double VopHPK = fitHPK->GetX(Qref, 35, 1200);

        TGraph *pointFBK = new TGraph();
        pointFBK->SetPoint(0, VopFBK, 50);
        pointFBK->SetMarkerStyle(33);
        pointFBK->SetMarkerColor(colorsFBK[fluenceindex]);
        mg_FBK->Add(pointFBK);
        mg_TOT->Add(pointFBK);

        TGraph *pointHPK = new TGraph();
        pointHPK->SetPoint(0, VopHPK, 50);
        pointHPK->SetMarkerStyle(33);
        pointHPK->SetMarkerColor(colorsHPK[fluenceindex]);
        mg_HPK->Add(pointHPK);
        mg_TOT->Add(pointHPK);

        if (VopFBK > VmaxFBK) VmaxFBK = VopFBK;
        if (VopHPK > VmaxHPK) VmaxHPK = VopHPK;
        if (VopFBK > VmaxTOT) VmaxTOT = VopFBK;
        if (VopHPK > VmaxTOT) VmaxTOT = VopHPK;

        leg_FBK->AddEntry(grFBK, ("#Phi = " + fluenceprint[fluenceindex] + " n_{eq}/cm^{2}").c_str(), "pl");
        leg_HPK->AddEntry(grHPK, ("#Phi = " + fluenceprint[fluenceindex] + " n_{eq}/cm^{2}").c_str(), "pl");
        leg_TOT->AddEntry(grFBK, ("FBK #Phi = " + fluenceprint[fluenceindex] + " n_{eq}/cm^{2}").c_str(), "pl");
        leg_TOT->AddEntry(grHPK, ("HPK #Phi = " + fluenceprint[fluenceindex] + " n_{eq}/cm^{2}").c_str(), "pl");
    }


    TGraph *pointopsx = new TGraph();
    pointopsx->SetPoint(0, 0, 0);
    pointopsx->SetMarkerStyle(33);
    pointopsx->SetMarkerColor(kBlack);
    leg_FBK_point->AddEntry(pointopsx, "Riferimento a Vop", "p");
    leg_HPK_point->AddEntry(pointopsx, "Riferimento a Vop", "p");
    leg_TOT_point->AddEntry(pointopsx, "Riferimento a Vop", "p");


    c1->cd(1);
    mg_FBK->SetTitle("#sigma_{DUT} a diverse fluenze (FBK)");
    mg_FBK->Draw("AP");
    double xmaxFBK = mg_FBK->GetXaxis()->GetXmax();
    double xminFBK = mg_FBK->GetXaxis()->GetXmin();
    if(VmaxFBK + 50 > xmaxFBK) mg_FBK->GetXaxis()->SetLimits(xminFBK, VmaxFBK + 50);
    mg_FBK->GetXaxis()->SetTitle("#left|V_{bias}#right| [V]");
    mg_FBK->GetYaxis()->SetTitle("#sigma_{DUT} [ps]");

    TLine *line50ps_FBK = new TLine(mg_FBK->GetXaxis()->GetXmin(), 50, mg_FBK->GetXaxis()->GetXmax(), 50);
    line50ps_FBK->SetLineColor(kGray+1);
    line50ps_FBK->SetLineWidth(1);
    line50ps_FBK->SetLineStyle(2);
    line50ps_FBK->Draw("SAME");
    leg_FBK_line->AddEntry(line50ps_FBK, "Soglia 50 ps", "l");

    TLine *line40ps_FBK = new TLine(mg_FBK->GetXaxis()->GetXmin(), 40, mg_FBK->GetXaxis()->GetXmax(), 40);
    line40ps_FBK->SetLineColor(kRed);
    line40ps_FBK->SetLineWidth(1);
    line40ps_FBK->SetLineStyle(2);
    line40ps_FBK->Draw("SAME");
    leg_FBK_line->AddEntry(line40ps_FBK, "Soglia 40 ps", "l");

    c1->cd(2);
    mg_HPK->SetTitle("#sigma_{DUT} a diverse fluenze (HPK)");
    mg_HPK->Draw("AP");
    double xmaxHPK = mg_HPK->GetXaxis()->GetXmax();
    double xminHPK = mg_HPK->GetXaxis()->GetXmin();
    if(VmaxHPK + 50 > xmaxHPK) mg_HPK->GetXaxis()->SetLimits(xminHPK, VmaxHPK + 50);
    mg_HPK->GetXaxis()->SetTitle("#left|V_{bias}#right| [V]");
    mg_HPK->GetYaxis()->SetTitle("#sigma_{DUT} [ps]");

    TLine *line50ps_HPK = new TLine(mg_HPK->GetXaxis()->GetXmin(), 50, mg_HPK->GetXaxis()->GetXmax(), 50);
    line50ps_HPK->SetLineColor(kGray+1);
    line50ps_HPK->SetLineWidth(1);
    line50ps_HPK->SetLineStyle(2);
    line50ps_HPK->Draw("SAME");
    leg_HPK_line->AddEntry(line50ps_HPK, "Soglia 50 ps", "l");

    TLine *line40ps_HPK = new TLine(mg_HPK->GetXaxis()->GetXmin(), 40, mg_HPK->GetXaxis()->GetXmax(), 40);
    line40ps_HPK->SetLineColor(kRed);
    line40ps_HPK->SetLineWidth(1);
    line40ps_HPK->SetLineStyle(2);
    line40ps_HPK->Draw("SAME");
    leg_HPK_line->AddEntry(line40ps_HPK, "Soglia 40 ps", "l");

    TCanvas *c2 = new TCanvas("c2", "c2", 1200, 600);
    mg_TOT->SetTitle("#sigma_{DUT} a diverse fluenze (FBK e HPK)");
    mg_TOT->Draw("AP");
    double xmaxTOT = mg_TOT->GetXaxis()->GetXmax();
    double xminTOT = mg_TOT->GetXaxis()->GetXmin();
    if(VmaxTOT + 50 > xmaxTOT) mg_TOT->GetXaxis()->SetLimits(xminTOT, VmaxTOT + 50);
    mg_TOT->GetXaxis()->SetTitle("#left|V_{bias}#right| [V]");
    mg_TOT->GetYaxis()->SetTitle("#sigma_{DUT} [ps]");

    TLine *line50ps_TOT = new TLine(mg_TOT->GetXaxis()->GetXmin(), 50, mg_TOT->GetXaxis()->GetXmax(), 50);
    line50ps_TOT->SetLineColor(kGray+1);
    line50ps_TOT->SetLineWidth(1);
    line50ps_TOT->SetLineStyle(2);
    line50ps_TOT->Draw("SAME");
    leg_TOT_line->AddEntry(line50ps_TOT, "Soglia 50 ps", "l");

    TLine *line40ps_TOT = new TLine(mg_TOT->GetXaxis()->GetXmin(), 40, mg_TOT->GetXaxis()->GetXmax(), 40);
    line40ps_TOT->SetLineColor(kRed);
    line40ps_TOT->SetLineWidth(1);
    line40ps_TOT->SetLineStyle(2);
    line40ps_TOT->Draw("SAME");
    leg_TOT_line->AddEntry(line40ps_TOT, "Soglia 40 ps", "l");


    c1->cd(1);
    leg_FBK->SetTextSize(0.03);
    leg_FBK->Draw();
    leg_FBK_line->SetTextSize(0.03);
    leg_FBK_line->Draw();
    leg_FBK_point->SetTextSize(0.03);
    leg_FBK_point->Draw();

    c1->cd(2);
    leg_HPK->SetTextSize(0.03);
    leg_HPK->Draw();
    leg_HPK_line->SetTextSize(0.03);
    leg_HPK_line->Draw();
    leg_HPK_point->SetTextSize(0.03);
    leg_HPK_point->Draw();

    c2->cd();
    leg_TOT->SetTextSize(0.03);
    leg_TOT->Draw();
    leg_TOT_line->SetTextSize(0.03);
    leg_TOT_line->Draw();
    leg_TOT_point->SetTextSize(0.03);
    leg_TOT_point->Draw();

    c1->SaveAs("graficisigma/curve_sigmadut_FBK_HPK.pdf");
    c2->SaveAs("graficisigma/curve_sigmadut_TOT.pdf");

    c1->SaveAs("graficisigma/curve_sigmadut_FBK_HPK.tex");
    c2->SaveAs("graficisigma/curve_sigmadut_TOT.tex");

}