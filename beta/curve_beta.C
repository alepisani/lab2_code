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

void curve_beta()
{
    TCanvas *c1 = new TCanvas("c1", "c1", 1800, 600);
    c1->Divide(2, 1);

    TMultiGraph *mg_FBK = new TMultiGraph();
    TMultiGraph *mg_HPK = new TMultiGraph();
    TMultiGraph *mg_TOT = new TMultiGraph();

    TLegend *leg_FBK = new TLegend(0.4, 0.7, 0.75, 0.9);
    TLegend *leg_FBK_line = new TLegend(0.4, 0.6, 0.75, 0.7);
    TLegend *leg_HPK = new TLegend(0.4, 0.7, 0.75, 0.9);
    TLegend *leg_HPK_line = new TLegend(0.4, 0.6, 0.75, 0.7);
    TLegend *leg_TOT = new TLegend(0.4, 0.7, 0.6, 0.9);
    TLegend *leg_TOT_line = new TLegend(0.4, 0.6, 0.6, 0.7);

    vector<int> runs_FBK = {5, 8, 7};
    vector<int> runs_HPK = {1, 9, 11};

   vector<string> fluences = {"New", "1e15", "15e15"};
   vector<string> fluenceprint = {"0", "1e15", "15e15"};
   vector<int> colorsFBK = {kGreen+3, kBlue, kRed+1};
   vector<int> colorsHPK = {kSpring-1, kAzure+1, kOrange+7};

    for(int i=0;i<3;i++)
    {
        int fluenceindex = i;
        TFile *inputFileFBK = new TFile(("Risultati/FBK_Run" + to_string(runs_FBK[i]) + "_" + fluences[fluenceindex] + ".root").c_str(), "READ");
        TFile *inputFileHPK = new TFile(("Risultati/HPK_Run" + to_string(runs_HPK[i]) + "_" + fluences[fluenceindex] + ".root").c_str(), "READ");

        TGraphErrors *grFBK = (TGraphErrors*)inputFileFBK->Get("gCharge");
        grFBK->SetMarkerStyle(20);
        grFBK->SetName(("gCharge_Run" + to_string(runs_FBK[i]) + "_FBK").c_str());
        grFBK->SetMarkerColor(colorsFBK[fluenceindex]);
        grFBK->SetLineColor(colorsFBK[fluenceindex]);
        mg_FBK->Add(grFBK);
        mg_TOT->Add(grFBK);

        TGraphErrors *grHPK = (TGraphErrors*)inputFileHPK->Get("gCharge");
        grHPK->SetMarkerStyle(34);
        grHPK->SetName(("gCharge_Run" + to_string(runs_HPK[i]) + "_HPK").c_str());
        grHPK->SetMarkerColor(colorsHPK[fluenceindex]);
        grHPK->SetLineColor(colorsHPK[fluenceindex]);
        mg_HPK->Add(grHPK);
        mg_TOT->Add(grHPK);

        leg_FBK->AddEntry(grFBK, ("FBK #Phi = " + fluenceprint[fluenceindex] + " n_{eq}/cm^{2}").c_str(), "pl");
        leg_HPK->AddEntry(grHPK, ("HPK #Phi = " + fluenceprint[fluenceindex] + " n_{eq}/cm^{2}").c_str(), "pl");
        leg_TOT->AddEntry(grFBK, ("FBK #Phi = " + fluenceprint[fluenceindex] + " n_{eq}/cm^{2}").c_str(), "pl");
        leg_TOT->AddEntry(grHPK, ("HPK #Phi = " + fluenceprint[fluenceindex] + " n_{eq}/cm^{2}").c_str(), "pl");
    }
    c1->cd(1);
    mg_FBK->SetTitle("Carica vs V_{bias} a diverse fluenze (FBK)");
    mg_FBK->Draw("AP");
    mg_FBK->GetXaxis()->SetTitle("#left|V_{bias}#right| [V]");
    mg_FBK->GetYaxis()->SetTitle("Carica [fC]");

    TLine *line8fC_FKB = new TLine(mg_FBK->GetXaxis()->GetXmin(), 8, mg_FBK->GetXaxis()->GetXmax(), 8);
    line8fC_FKB->SetLineColor(kGray);
    line8fC_FKB->SetLineWidth(1);
    line8fC_FKB->SetLineStyle(2);
    line8fC_FKB->Draw("SAME");
    leg_FBK_line->AddEntry(line8fC_FKB, "Soglia 8 fC", "l");

    TLine *line15fC_FKB = new TLine(mg_FBK->GetXaxis()->GetXmin(), 15, mg_FBK->GetXaxis()->GetXmax(), 15);
    line15fC_FKB->SetLineColor(kBlack);
    line15fC_FKB->SetLineWidth(1);
    line15fC_FKB->SetLineStyle(2);
    line15fC_FKB->Draw("SAME");
    leg_FBK_line->AddEntry(line15fC_FKB, "Soglia 15 fC", "l");

    c1->cd(2);
    mg_HPK->SetTitle("Carica vs V_{bias} a diverse fluenze (HPK)");
    mg_HPK->Draw("AP");
    mg_HPK->GetXaxis()->SetTitle("#left|V_{bias}#right| [V]");
    mg_HPK->GetYaxis()->SetTitle("Carica [fC]");

    TLine *line8fC_HPK = new TLine(mg_HPK->GetXaxis()->GetXmin(), 8, mg_HPK->GetXaxis()->GetXmax(), 8);
    line8fC_HPK->SetLineColor(kGray);
    line8fC_HPK->SetLineStyle(2);
    line8fC_HPK->SetLineStyle(2);
    line8fC_HPK->Draw("SAME");
    leg_HPK_line->AddEntry(line8fC_HPK, "Soglia 8 fC", "l");

    TLine *line15fC_HPK = new TLine(mg_HPK->GetXaxis()->GetXmin(), 15, mg_HPK->GetXaxis()->GetXmax(), 15);
    line15fC_HPK->SetLineColor(kBlack);
    line15fC_HPK->SetLineWidth(1);
    line15fC_HPK->SetLineStyle(2);
    line15fC_HPK->Draw("SAME");
    leg_HPK_line->AddEntry(line15fC_HPK, "Soglia 15 fC", "l");

    TCanvas *c2 = new TCanvas("c2", "c2", 1200, 600);
    mg_TOT->SetTitle("Carica vs V_{bias} a diverse fluenze (FBK e HPK)");
    mg_TOT->Draw("AP");
    mg_TOT->GetXaxis()->SetTitle("#left|V_{bias}#right| [V]");
    mg_TOT->GetYaxis()->SetTitle("Carica [fC]");

    TLine *line8fC_TOT = new TLine(mg_TOT->GetXaxis()->GetXmin(), 8, mg_TOT->GetXaxis()->GetXmax(), 8);
    line8fC_TOT->SetLineColor(kGray);
    line8fC_TOT->SetLineWidth(1);
    line8fC_TOT->SetLineStyle(2);
    line8fC_TOT->Draw("SAME");
    leg_TOT_line->AddEntry(line8fC_TOT, "Soglia 8 fC", "l");

    TLine *line15fC_TOT = new TLine(mg_TOT->GetXaxis()->GetXmin(), 15, mg_TOT->GetXaxis()->GetXmax(), 15);
    line15fC_TOT->SetLineColor(kBlack);
    line15fC_TOT->SetLineWidth(1);
    line15fC_TOT->SetLineStyle(2);
    line15fC_TOT->Draw("SAME");
    leg_TOT_line->AddEntry(line15fC_TOT, "Soglia 15 fC", "l");

    for(int i=0;i<3;i++)
    {
        int fluenceindex = i;

        TFile *inputFileFBK = new TFile(("Risultati/FBK_Run" + to_string(runs_FBK[i]) + "_" + fluences[fluenceindex] + ".root").c_str(), "READ");
        TFile *inputFileHPK = new TFile(("Risultati/HPK_Run" + to_string(runs_HPK[i]) + "_" + fluences[fluenceindex] + ".root").c_str(), "READ"); 

        TF1 *fitFBK = (TF1*)inputFileFBK->Get("fCharge");
        fitFBK->SetName(("fCharge_Run" + to_string(runs_FBK[i]) + "_FBK").c_str());
        fitFBK->SetLineColor(colorsFBK[fluenceindex]);
        c1->cd(1);
        fitFBK->Draw("SAME");

        TF1 *fitHPK = (TF1*)inputFileHPK->Get("fCharge");
        fitHPK->SetName(("fCharge_Run" + to_string(runs_HPK[i]) + "_HPK").c_str());
        fitHPK->SetLineColor(colorsHPK[fluenceindex]);
        c1->cd(2);
        fitHPK->Draw("SAME");

        c2->cd();
        fitFBK->Draw("SAME");
        fitHPK->Draw("SAME");
    }

    c1->cd(1);
    leg_FBK->SetTextSize(0.03);
    leg_FBK->Draw();
    leg_FBK_line->SetTextSize(0.03);
    leg_FBK_line->Draw();

    c1->cd(2);
    leg_HPK->SetTextSize(0.03);
    leg_HPK->Draw();
    leg_HPK_line->SetTextSize(0.03);
    leg_HPK_line->Draw();

    c2->cd();
    leg_TOT->SetTextSize(0.03);
    leg_TOT->Draw();
    leg_TOT_line->SetTextSize(0.03);
    leg_TOT_line->Draw();

}