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

using namespace std;

void curve_beta()
{
    string prod = "HPK";
    string fluence[3] = {"New", "1e15", "15e15"};

    bool allruns = false;

    double fluence_val;

    int colors[] = {kBlack, kRed, kBlue, kGreen+2, kMagenta, kCyan+2, kOrange+7, kViolet+1, kTeal+1, kAzure+1};
 
    vector<int> runs;

    if(prod == "FBK")
    {
        if(!allruns)
            runs = {5, 8, 7};
        else
            runs = {4, 5, 8, 16, 7, 12};

    }
    else
    {
        if(!allruns)
            runs = {1, 9, 11};
        else
            runs = {1, 2, 3, 6, 9, 10, 17, 18, 11, 14, 15, 19};
    }

    TCanvas *c1 = new TCanvas("c1", "c1", 800, 600);
    TMultiGraph *mg_charge = new TMultiGraph();
    TLegend *leg_charge = new TLegend(0.7, 0.7, 0.9, 0.9);


    TCanvas *c2 = new TCanvas("c2", "c2", 1800, 600);
    c2->Divide(2,1);
    TMultiGraph *mg_sigmaDUT20 = new TMultiGraph();
    TLegend *leg_sigmaDUT20 = new TLegend(0.7, 0.7, 0.9, 0.9);

    TMultiGraph *mg_sigmaDUT70 = new TMultiGraph();
    TLegend *leg_sigmaDUT70 = new TLegend(0.7, 0.7, 0.9, 0.9);

    TCanvas *c3 = new TCanvas("c3", "c3", 800, 600);
    TMultiGraph *mg_sigmaJitter = new TMultiGraph();
    TLegend *leg_sigmaJitter = new TLegend(0.7, 0.7, 0.9, 0.9);

    TCanvas *c4 = new TCanvas("c4", "c4", 1800, 600);
    c4->Divide(2,1);
    TMultiGraph *mg_sigmaLandau20 = new TMultiGraph();
    TLegend *leg_sigmaLandau20 = new TLegend(0.7, 0.7, 0.9, 0.9);

    TMultiGraph *mg_sigmaLandau70 = new TMultiGraph();
    TLegend *leg_sigmaLandau70 = new TLegend(0.7, 0.7, 0.9, 0.9);

    for(int i=0; i<runs.size(); i++)
    {
        string thisfluence = fluence[i*3/runs.size()];
    

        int run = runs[i];
        string filename = "Risultati/" + prod + "_Run" + to_string(run) + "_" + thisfluence + ".root";
        TFile *file = TFile::Open(filename.c_str());

        TGraphErrors *gr_charge = (TGraphErrors*)file->Get("gCharge");

        gr_charge->SetLineColor(colors[i]);
        gr_charge->SetMarkerColor(colors[i]);
        gr_charge->SetMarkerStyle(20);
        mg_charge->Add(gr_charge);

        TGraphErrors *gr_sigmaDUT20 = (TGraphErrors*)file->Get("gSigma20DUT");

        gr_sigmaDUT20->SetLineColor(colors[i]);
        gr_sigmaDUT20->SetMarkerColor(colors[i]);
        gr_sigmaDUT20->SetMarkerStyle(20);
        mg_sigmaDUT20->Add(gr_sigmaDUT20);

        TGraphErrors *gr_sigmaDUT70 = (TGraphErrors*)file->Get("gSigma70DUT");

        gr_sigmaDUT70->SetLineColor(colors[i]);
        gr_sigmaDUT70->SetMarkerColor(colors[i]);
        gr_sigmaDUT70->SetMarkerStyle(20);
        mg_sigmaDUT70->Add(gr_sigmaDUT70);

        TGraphErrors *gr_sigmaJitter = (TGraphErrors*)file->Get("gSigmaJitter");

        gr_sigmaJitter->SetLineColor(colors[i]);
        gr_sigmaJitter->SetMarkerColor(colors[i]);
        gr_sigmaJitter->SetMarkerStyle(20);
        mg_sigmaJitter->Add(gr_sigmaJitter);

        TGraphErrors *gr_sigmaLandau20 = (TGraphErrors*)file->Get("gSigmaLandau20");

        gr_sigmaLandau20->SetLineColor(colors[i]);
        gr_sigmaLandau20->SetMarkerColor(colors[i]);
        gr_sigmaLandau20->SetMarkerStyle(20);
        mg_sigmaLandau20->Add(gr_sigmaLandau20);

        TGraphErrors *gr_sigmaLandau70 = (TGraphErrors*)file->Get("gSigmaLandau70");

        gr_sigmaLandau70->SetLineColor(colors[i]);
        gr_sigmaLandau70->SetMarkerColor(colors[i]);
        gr_sigmaLandau70->SetMarkerStyle(20);
        mg_sigmaLandau70->Add(gr_sigmaLandau70);

        string leg_entry = thisfluence + " Run " + to_string(run);
        leg_charge->AddEntry(gr_charge, leg_entry.c_str(), "lp");
        leg_sigmaDUT20->AddEntry(gr_sigmaDUT20, leg_entry.c_str(), "lp");
        leg_sigmaDUT70->AddEntry(gr_sigmaDUT70, leg_entry.c_str(), "lp");
        leg_sigmaJitter->AddEntry(gr_sigmaJitter, leg_entry.c_str(), "lp");
        leg_sigmaLandau20->AddEntry(gr_sigmaLandau20, leg_entry.c_str(), "lp");
        leg_sigmaLandau70->AddEntry(gr_sigmaLandau70, leg_entry.c_str(), "lp");

        file->Close();
    }

    c1->cd();
    mg_charge->Draw("AP");
    mg_charge->SetTitle("Charge vs Voltage;Voltage [V];Charge [fC]");
    mg_charge->GetXaxis()->SetTitleSize(0.05);
    mg_charge->GetYaxis()->SetTitleSize(0.05);
    mg_charge->GetXaxis()->SetLabelSize(0.05);
    mg_charge->GetYaxis()->SetLabelSize(0.05);
    leg_charge->Draw();

    c2->cd(1);
    mg_sigmaDUT20->Draw("AP");
    mg_sigmaDUT20->SetTitle("Sigma DUT 20 vs Voltage;Voltage [V];Sigma DUT 20 [ps]");
    mg_sigmaDUT20->GetXaxis()->SetTitleSize(0.05);
    mg_sigmaDUT20->GetYaxis()->SetTitleSize(0.05);
    mg_sigmaDUT20->GetXaxis()->SetLabelSize(0.05);
    mg_sigmaDUT20->GetYaxis()->SetLabelSize(0.05);
    leg_sigmaDUT20->Draw();

    c2->cd(2);
    mg_sigmaDUT70->Draw("AP");
    mg_sigmaDUT70->SetTitle("Sigma DUT 70 vs Voltage;Voltage [V];Sigma DUT 70 [ps]");
    mg_sigmaDUT70->GetXaxis()->SetTitleSize(0.05);
    mg_sigmaDUT70->GetYaxis()->SetTitleSize(0.05);
    mg_sigmaDUT70->GetXaxis()->SetLabelSize(0.05);
    mg_sigmaDUT70->GetYaxis()->SetLabelSize(0.05);
    leg_sigmaDUT70->Draw();

    c3->cd();
    mg_sigmaJitter->Draw("AP");
    mg_sigmaJitter->SetTitle("Sigma Jitter vs Voltage;Voltage [V];Sigma Jitter [ps]");
    mg_sigmaJitter->GetXaxis()->SetTitleSize(0.05);
    mg_sigmaJitter->GetYaxis()->SetTitleSize(0.05);
    mg_sigmaJitter->GetXaxis()->SetLabelSize(0.05);
    mg_sigmaJitter->GetYaxis()->SetLabelSize(0.05);
    leg_sigmaJitter->Draw();

    c4->cd(1);
    mg_sigmaLandau20->Draw("AP");
    mg_sigmaLandau20->SetTitle("Sigma Landau 20 vs Voltage;Voltage [V];Sigma Landau 20 [ps]");
    mg_sigmaLandau20->GetXaxis()->SetTitleSize(0.05);
    mg_sigmaLandau20->GetYaxis()->SetTitleSize(0.05);
    mg_sigmaLandau20->GetXaxis()->SetLabelSize(0.05);
    mg_sigmaLandau20->GetYaxis()->SetLabelSize(0.05);
    leg_sigmaLandau20->Draw();

    c4->cd(2);
    mg_sigmaLandau70->Draw("AP");
    mg_sigmaLandau70->SetTitle("Sigma Landau 70 vs Voltage;Voltage [V];Sigma Landau 70 [ps]");
    mg_sigmaLandau70->GetXaxis()->SetTitleSize(0.05);
    mg_sigmaLandau70->GetYaxis()->SetTitleSize(0.05);
    mg_sigmaLandau70->GetXaxis()->SetLabelSize(0.05);
    mg_sigmaLandau70->GetYaxis()->SetLabelSize(0.05);
    leg_sigmaLandau70->Draw();
}