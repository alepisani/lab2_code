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

void res_temporale()
{

    vector<double> Vbias;
    vector<string> Vbias_str;
    
    string fluence = "New";
    string Prod = "HPK";
    vector<int> runvector = {1,2};

    TCanvas *c1 = new TCanvas("c1", "c1", 1800, 600);
    c1->Divide(2, 1);

    TMultiGraph *mg_sx = new TMultiGraph();
    TMultiGraph *mg_dx = new TMultiGraph();

    TLegend *leg_sx = new TLegend(0.65, 0.8, 0.9, 0.9);
    TLegend *leg_sx_line = new TLegend(0.65, 0.7, 0.9, 0.8);
    TLegend *leg_dx = new TLegend(0.65, 0.8, 0.9, 0.9);
    TLegend *leg_dx_line = new TLegend(0.65, 0.7, 0.9, 0.8);

    TFile *input1 = new TFile(Form("Risultati/%s_Run%d_%s.root", Prod.c_str(), runvector[0], fluence.c_str()), "READ");
    TFile *input2 = new TFile(Form("Risultati/%s_Run%d_%s.root", Prod.c_str(), runvector[1], fluence.c_str()), "READ");

    c1->cd(1);

    TGraphErrors *grsx20 = (TGraphErrors*)input1->Get("gSigma20DUT");
    grsx20->SetMarkerStyle(20);
    grsx20->SetMarkerColor(kBlue);
    grsx20->SetLineColor(kBlue);
    grsx20->SetName(Form("gSigma20DUT_Run%d", runvector[0]));
    mg_sx->Add(grsx20);
    leg_sx->AddEntry(grsx20, "#sigma_{20} DUT", "lp");

    TGraphErrors *grsx70 = (TGraphErrors*)input1->Get("gSigma70DUT");
    grsx70->SetMarkerStyle(20);
    grsx70->SetMarkerColor(kRed);
    grsx70->SetLineColor(kRed);
    grsx70->SetName(Form("gSigma70DUT_Run%d", runvector[0]));
    mg_sx->Add(grsx70);
    leg_sx->AddEntry(grsx70, "#sigma_{70} DUT", "lp");

    string isnew = (fluence=="New") ? "Nuovo" : "Irraggiato";

    mg_sx->SetTitle(Form("%s Run %d (%s);\\left|V_{bias}\\right| [V];\\sigma_\\text{DUT}\\text{[ ps]}", Prod.c_str(), runvector[0], isnew.c_str()));
    mg_sx->Draw("AP");
    leg_sx->SetTextSize(0.03);
    leg_sx->Draw("SAME");

    TF1* og_functionsx = (TF1*)input1->Get("fCharge");
    og_functionsx->SetName(Form("fCharge_Run%d_old", runvector[0]));
    string newnamesx = Form("fCharge_Run%d_old", runvector[0]);
    TF1 *new_functionsx = new TF1(newnamesx.c_str(),"pol1 + exp([2]+[3]*x) ",0,1200);
    new_functionsx->SetParameters(og_functionsx->GetParameter(0), og_functionsx->GetParameter(1), og_functionsx->GetParameter(2), og_functionsx->GetParameter(3));

    double V8sx = new_functionsx->GetX(8.,35,1200);
    double V15sx = new_functionsx->GetX(15.,35,1200);

    double Vopsx = (fluence=="New") ? V15sx : V8sx;

    TGraphErrors *chargesx = (TGraphErrors*)input1->Get("gCharge");
    
    double Vmaxopsx = chargesx->GetX()[chargesx->GetN()-1];
    double smaxopsx = (fluence=="New") ? 40 : 50;

    double Yminsx = mg_sx->GetYaxis()->GetXmin();
    double Ymaxsx = mg_sx->GetYaxis()->GetXmax();

    double Xminsx = mg_sx->GetXaxis()->GetXmin();
    double Xmaxsx = mg_sx->GetXaxis()->GetXmax();

    if(Vopsx > Xmaxsx) Xmaxsx = Vopsx + 50;
    mg_sx->GetXaxis()->SetLimits(Xminsx, Xmaxsx);

    if(Yminsx > 40) Yminsx = 40;
    mg_sx->GetYaxis()->SetRangeUser(Yminsx, Ymaxsx);

    TLine *lineopsxvert = new TLine(Vopsx,Yminsx,Vopsx,50);
    lineopsxvert->SetLineColor(kBlack);
    lineopsxvert->SetLineStyle(2);
    lineopsxvert->Draw("SAME");

    TLine *lineopsxhor = new TLine(Xminsx,50,Vopsx,50);
    lineopsxhor->SetLineColor(kBlack);
    lineopsxhor->SetLineStyle(2);
    lineopsxhor->Draw("SAME");

    leg_sx_line->AddEntry(lineopsxvert, Form("V_{op} = %.1f V", Vopsx), "l");
    leg_sx_line->SetTextSize(0.03);
    leg_sx_line->Draw("SAME");

    TGraph *pointopsx = new TGraph();
    pointopsx->SetPoint(0, Vopsx, 50);
    pointopsx->SetMarkerStyle(2);
    pointopsx->SetMarkerColor(kBlack);
    pointopsx->Draw("P SAME");

    
    TLine *linemaxopsxvert = new TLine(Vmaxopsx,Yminsx,Vmaxopsx,smaxopsx);
    linemaxopsxvert->SetLineColor(kRed);
    linemaxopsxvert->SetLineStyle(2);
    linemaxopsxvert->Draw("SAME");

    TLine *linemaxopsxhor = new TLine(Xminsx,smaxopsx,Vmaxopsx,smaxopsx);
    linemaxopsxhor->SetLineColor(kRed);
    linemaxopsxhor->SetLineStyle(2);
    linemaxopsxhor->Draw("SAME");

    leg_sx_line->AddEntry(linemaxopsxvert, Form("V_{max,op} = %.1f V", Vmaxopsx), "l");
    leg_sx_line->SetTextSize(0.03);
    leg_sx_line->Draw("SAME");

    TGraph *pointmaxopsx = new TGraph();
    pointmaxopsx->SetPoint(0, Vmaxopsx, smaxopsx);
    pointmaxopsx->SetMarkerStyle(2);
    pointmaxopsx->SetMarkerColor(kRed);
    pointmaxopsx->Draw("P SAME");



    c1->cd(2);

    TGraphErrors *grdx20 = (TGraphErrors*)input2->Get("gSigma20DUT");
    grdx20->SetMarkerStyle(20);
    grdx20->SetMarkerColor(kBlue);
    grdx20->SetLineColor(kBlue);
    grdx20->SetName(Form("gSigma20DUT_Run%d", runvector[1]));
    mg_dx->Add(grdx20);
    leg_dx->AddEntry(grdx20, "#sigma_{20} DUT", "lp");

    TGraphErrors *grdx70 = (TGraphErrors*)input2->Get("gSigma70DUT");
    grdx70->SetMarkerStyle(20);
    grdx70->SetMarkerColor(kRed);
    grdx70->SetLineColor(kRed);
    grdx70->SetName(Form("gSigma70DUT_Run%d", runvector[1]));
    mg_dx->Add(grdx70);
    leg_dx->AddEntry(grdx70, "#sigma_{70} DUT", "lp");

    mg_dx->SetTitle(Form("%s Run %d (%s);\\left|V_{bias}\\right| [V];#sigma_\\text{DUT}\\,[\\text{ps}]", Prod.c_str(), runvector[1], isnew.c_str()));
    mg_dx->Draw("AP");
    leg_dx->SetTextSize(0.03);
    leg_dx->Draw("SAME");

    TF1* og_functiondx = (TF1*)input2->Get("fCharge");
    og_functiondx->SetName(Form("fCharge_Run%d_old", runvector[1]));
    string newnamedx = Form("fCharge_Run%d_old", runvector[1]);
    TF1 *new_functiondx = new TF1(newnamedx.c_str(),"pol1 + exp([2]+[3]*x) ",0,1200);
    new_functiondx->SetParameters(og_functiondx->GetParameter(0), og_functiondx->GetParameter(1), og_functiondx->GetParameter(2), og_functiondx->GetParameter(3));

    double V8dx = new_functiondx->GetX(8.,35,1200);
    double V15dx = new_functiondx->GetX(15.,35,1200);

    double Vopdx = (fluence=="New") ? V15dx : V8dx;

    TGraphErrors *chargedx = (TGraphErrors*)input2->Get("gCharge");
    
    double Vmaxopdx = chargedx->GetX()[chargedx->GetN()-1];
    double smaxopdx = (fluence=="New") ? 40 : 50;

    double Ymindx = mg_dx->GetYaxis()->GetXmin();
    double Ymaxdx = mg_dx->GetYaxis()->GetXmax();

    double Xmindx = mg_dx->GetXaxis()->GetXmin();
    double Xmaxdx = mg_dx->GetXaxis()->GetXmax();

    if(Vopdx > Xmaxdx) Xmaxdx = Vopdx + 50;
    mg_dx->GetXaxis()->SetLimits(Xmindx, Xmaxdx);

    if(Ymindx > 40) Ymindx = 40;
    mg_dx->GetYaxis()->SetRangeUser(Ymindx, Ymaxdx);

    TLine *lineopdxvert = new TLine(Vopdx,Ymindx,Vopdx,50);
    lineopdxvert->SetLineColor(kBlack);
    lineopdxvert->SetLineStyle(2);
    lineopdxvert->Draw("SAME");

    TLine *lineopdxhor = new TLine(Xmindx,50,Vopdx,50);
    lineopdxhor->SetLineColor(kBlack);
    lineopdxhor->SetLineStyle(2);
    lineopdxhor->Draw("SAME");

    leg_dx_line->AddEntry(lineopdxvert, Form("V_{op} = %.1f V", Vopdx), "l");
    leg_dx_line->SetTextSize(0.03);
    leg_dx_line->Draw("SAME");

    TGraph *pointopdx = new TGraph();
    pointopdx->SetPoint(0, Vopdx, 50);
    pointopdx->SetMarkerStyle(2);
    pointopdx->SetMarkerColor(kBlack);
    pointopdx->Draw("P SAME");

    TLine *linemaxopdxvert = new TLine(Vmaxopdx,Ymindx,Vmaxopdx,smaxopdx);
    linemaxopdxvert->SetLineColor(kRed);
    linemaxopdxvert->SetLineStyle(2);
    linemaxopdxvert->Draw("SAME");


    TLine *linemaxopdxhor = new TLine(Xmindx,smaxopdx,Vmaxopdx,smaxopdx);
    linemaxopdxhor->SetLineColor(kRed);
    linemaxopdxhor->SetLineStyle(2);
    linemaxopdxhor->Draw("SAME");

    leg_dx_line->AddEntry(linemaxopdxvert, Form("V_{max,op} = %.1f V", Vmaxopdx), "l");
    leg_dx_line->SetTextSize(0.03);
    leg_dx_line->Draw("SAME");

    TGraph *pointmaxopdx = new TGraph();
    pointmaxopdx->SetPoint(0, Vmaxopdx, smaxopdx);
    pointmaxopdx->SetMarkerStyle(2);
    pointmaxopdx->SetMarkerColor(kRed);
    pointmaxopdx->Draw("P SAME");


    c1->SaveAs(Form("graficisigma/PDF%s_Run%d_Run%d_ResTemporale.pdf", Prod.c_str(), runvector[0], runvector[1]));
    c1->SaveAs(Form("graficisigma/%s_Run%d_Run%d_ResTemporale.tex", Prod.c_str(), runvector[0], runvector[1]));

    TCanvas *c2 = new TCanvas("c2", "c2", 1200, 600);
    grsx20->Draw("AP");
    grsx70->Draw("P SAME");
    lineopsxvert->Draw("SAME");
    lineopsxhor->Draw("SAME");
    linemaxopsxvert->Draw("SAME");
    linemaxopsxhor->Draw("SAME");
    leg_sx->Draw("SAME");
    leg_sx_line->Draw("SAME");
    pointopsx->Draw("P SAME");
    pointmaxopsx->Draw("P SAME");
}