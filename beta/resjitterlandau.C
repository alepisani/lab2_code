#include <iostream>
#include <iomanip>
#include <fstream>
#include <sstream>

#include <TH1D.h>
#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TF1.h>
#include <TMultiGraph.h>
#include <TStyle.h>
#include <TLine.h>
#include <TLegend.h>

double sigmaMCP = 15.;
double sigmaMCPErr = 1.;

using namespace std;

void resjitterlandau()
{

    vector<double> Vbias;
    vector<string> Vbias_str;
    
    string fluence = "New";
    string Prod = "FBK";
    vector<int> runvector = {4,5};

    TCanvas *c1 = new TCanvas("c1", "c1", 1800, 600);
    c1->Divide(2, 1);

    TMultiGraph *mg_sx = new TMultiGraph();
    TMultiGraph *mg_dx = new TMultiGraph();

    TLegend *leg_sx = new TLegend(0.75, 0.8, 0.9, 0.9);
    TLegend *leg_dx = new TLegend(0.75, 0.8, 0.9, 0.9);
    TLegend *leg_title = new TLegend(0.8, 0.8, 0.9, 0.9);


    TFile *input1 = new TFile(Form("Risultati/%s_Run%d_%s.root", Prod.c_str(), runvector[0], fluence.c_str()), "READ");
    TFile *input2 = new TFile(Form("Risultati/%s_Run%d_%s.root", Prod.c_str(), runvector[1], fluence.c_str()), "READ");

    c1->cd(1);

    TGraphErrors *grsxjitter = (TGraphErrors*)input1->Get("gSigmaJitter");
    grsxjitter->SetMarkerStyle(20);
    grsxjitter->SetMarkerColor(kBlue);
    grsxjitter->SetLineColor(kBlue);
    grsxjitter->SetName(Form("gSigma20DUT_Run%d", runvector[0]));
    mg_sx->Add(grsxjitter);
    leg_sx->AddEntry(grsxjitter, "sigmajitter", "lp");
    leg_title->AddEntry(grsxjitter, "sigmajitter", "lp");

    TGraphErrors *grsxlandau = (TGraphErrors*)input1->Get("gSigmaLandau20");
    grsxlandau->SetMarkerStyle(20);
    grsxlandau->SetMarkerColor(kRed);
    grsxlandau->SetLineColor(kRed);
    grsxlandau->SetName(Form("gSigmaLandau20DUT_Run%d", runvector[0]));
    mg_sx->Add(grsxlandau);
    leg_sx->AddEntry(grsxlandau, "sigmalandau", "lp");
    leg_title->AddEntry(grsxlandau, "sigmalandau", "lp");

    mg_sx->SetTitle(Form("%s Run %d (%s);VbiasV;sigmaps", Prod.c_str(), runvector[0], fluence.c_str()));
    mg_sx->Draw("AP");
    leg_sx->SetTextSize(0.03);
    leg_sx->Draw("SAME");

    c1->cd(2);

    TGraphErrors *grdxjitter = (TGraphErrors*)input2->Get("gSigmaJitter");
    grdxjitter->SetMarkerStyle(20);
    grdxjitter->SetMarkerColor(kBlue);
    grdxjitter->SetLineColor(kBlue);
    grdxjitter->SetName(Form("gSigmaJitterDUT_Run%d", runvector[1]));
    mg_dx->Add(grdxjitter);
    leg_dx->AddEntry(grdxjitter, "sigmajitter", "lp");

    TGraphErrors *grdxlandau = (TGraphErrors*)input2->Get("gSigmaLandau20");
    grdxlandau->SetMarkerStyle(20);
    grdxlandau->SetMarkerColor(kRed);
    grdxlandau->SetLineColor(kRed);
    grdxlandau->SetName(Form("gSigmaLandau20DUT_Run%d", runvector[1]));
    mg_dx->Add(grdxlandau);
    leg_dx->AddEntry(grdxlandau, "sigmalandau", "lp");

    mg_dx->SetTitle(Form("%s Run %d (%s);VbiasV;sigmaps", Prod.c_str(), runvector[1], fluence.c_str()));
    mg_dx->Draw("AP");
    leg_dx->SetTextSize(0.03);
    leg_dx->Draw("SAME");


    //c1->SaveAs(Form("CurveJL/PDF%s_Run%d_Run%d_ResJL.pdf", Prod.c_str(), runvector[0], runvector[1]));
    //c1->SaveAs(Form("CurveJL/%s_Run%d_Run%d_ResJL.tex", Prod.c_str(), runvector[0], runvector[1]));

    TCanvas *c2 = new TCanvas("c2", "c2", 1200, 600);
    mg_sx->Draw("AP");
    leg_sx->SetTextSize(0.03);
    leg_title->Draw("SAME");

    vector<double> Rsx, Rdx, Rsx_err, Rdx_err;
    for (int i = 0; i < grsxjitter->GetN(); i++)
    {
        double x, yjitter, ylandau;
        grsxjitter->GetPoint(i, x, yjitter);
        grsxlandau->GetPoint(i, x, ylandau);
        Rsx.push_back(yjitter / ylandau);
        Rsx_err.push_back(Rsx.back() * sqrt(pow(grsxjitter->GetErrorY(i) / yjitter, 2) + pow(grsxlandau->GetErrorY(i) / ylandau, 2)));
    }
    
    for(int i = 0; i < grdxjitter->GetN(); i++)
    {
        double x, yjitter, ylandau;
        grdxjitter->GetPoint(i, x, yjitter);
        grdxlandau->GetPoint(i, x, ylandau);
        Rdx.push_back(yjitter / ylandau);
        Rdx_err.push_back(Rdx.back() * sqrt(pow(grdxjitter->GetErrorY(i) / yjitter, 2) + pow(grdxlandau->GetErrorY(i) / ylandau, 2)));
    }

    TCanvas *c3 = new TCanvas("c3", "c3", 900, 600);

    TMultiGraph *mgconfronto = new TMultiGraph();
    TLegend *legconfronto = new TLegend(0.7, 0.75, 0.9, 0.9);

    TGraphErrors *grJitter = (TGraphErrors*)input1->Get("gSigmaJitter");
    grJitter->SetMarkerStyle(20);
    grJitter->SetMarkerColor(kBlue);
    grJitter->SetLineColor(kBlue);
    grJitter->SetName(Form("gSigmaJitterDUT_Run%d", runvector[0]));
    mgconfronto->Add(grJitter);
    legconfronto->AddEntry(grJitter, "Jitter", "lp");

    TGraphErrors *grLandau20 = (TGraphErrors*)input1->Get("gSigmaLandau20");
    grLandau20->SetMarkerStyle(20);
    grLandau20->SetMarkerColor(kRed);
    grLandau20->SetLineColor(kRed);
    grLandau20->SetName(Form("gSigmaLandau20DUT_Run%d", runvector[0]));
    mgconfronto->Add(grLandau20);
    legconfronto->AddEntry(grLandau20, "Landau CFD 20", "lp");

    TGraphErrors *grLandau70 = (TGraphErrors*)input1->Get("gSigmaLandau70");
    grLandau70->SetMarkerStyle(20);
    grLandau70->SetMarkerColor(kGreen+2);
    grLandau70->SetLineColor(kGreen+2);
    grLandau70->SetName(Form("gSigmaLandau70DUT_Run%d", runvector[0]));
    mgconfronto->Add(grLandau70);
    legconfronto->AddEntry(grLandau70, "Landau CFD 70", "lp");

    mgconfronto->SetTitle("Confronto;VbiasV;sigmaps");
    mgconfronto->Draw("AP");
    legconfronto->SetTextSize(0.03);
    legconfronto->Draw("SAME");





}