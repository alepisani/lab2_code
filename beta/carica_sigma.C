#include <iostream>
#include <iomanip>
#include <fstream>

#include <TFile.h>
#include <TTree.h>
#include <TBranch.h>
#include <TGraphErrors.h>
#include <TCanvas.h>
#include <TH1D.h>
#include <TStyle.h>
#include <TLegend.h>
#include <TF1.h>
#include <TLine.h>

using namespace std;

int biasVoltage = 120;
int Run = 5;
string Prod = "FBK";
string fluence = "New";

bool force_fit = true;

double langaufun(double *x, double *par); //Documentazione https://root.cern/doc/v636/langaus_8C.html

void carica_sigma()
{
    gStyle->SetOptStat(110011);

    string suffix = "";
    if(fluence != "New") suffix = "_" + fluence;

    string inputFolder;
    if(Prod == "FBK")
        inputFolder = Prod + "/Run" + to_string(Run) + "_PRE_LF-FBK_QC-TS_W16_S13_LGAD-B" + suffix + "/";
    else
        inputFolder = Prod + "/Batch2/Run" + to_string(Run) + "_PRE_HPK_QC-TS_W82_S2_LGAD-B" + suffix + "/";

    string inputName   = "stats_Sr_Run" + to_string(Run) + "_Ch0-" + to_string(biasVoltage) + "V_trig2750V.root";

    TFile *inputFile = new TFile(("Misure_clean/" + inputFolder + inputName).c_str(), "READ");
    TTree *tree = (TTree*)inputFile->Get("Analysis");
    double tree_area, tree_cfd20_DUT, tree_cfd70_DUT, tree_cfd20_MCP, tree_rms, tree_dvdt;
    tree->SetBranchAddress("area_new", &tree_area);
    tree->SetBranchAddress("cfd20_DUT", &tree_cfd20_DUT);
    tree->SetBranchAddress("cfd70_DUT", &tree_cfd70_DUT);
    tree->SetBranchAddress("cfd20_MCP", &tree_cfd20_MCP);
    tree->SetBranchAddress("rms", &tree_rms);
    tree->SetBranchAddress("dvdt", &tree_dvdt);

    double R_ampli = 4.7; // kOhm

    int Nbins_carica = 200;
    double binmin_carica = 0;
    double binmax_carica = 150;

    int Nbins_sigma_20 = 300;
    double binmin_sigma_20 = 0;
    double binmax_sigma_20 = 2;

    int Nbins_sigma_70 = 200;
    double binmin_sigma_70 = 0;
    double binmax_sigma_70 = 2.5;

    int Nbins_RMS = 170;
    double binmin_RMS = 0;
    double binmax_RMS = 9;

    int Nbins_dvdt = 107;
    double binmin_dvdt = 0;
    double binmax_dvdt = 600;

    TH1D *h_carica = new TH1D("h_carica", "Carica raccolta;Carica [fC];Conteggi", Nbins_carica, binmin_carica, binmax_carica);
    TH1D *h_sigma_20 = new TH1D("h_sigma_20", "Risoluzione temporale (20%);t_{DUT(20%)}-t_{MCP(20%)} [ns];Conteggi", Nbins_sigma_20, binmin_sigma_20, binmax_sigma_20);
    TH1D *h_sigma_70 = new TH1D("h_sigma_70", "Risoluzione temporale (70%);t_{DUT(70%)}-t_{MCP(20%)} [ns];Conteggi", Nbins_sigma_70, binmin_sigma_70, binmax_sigma_70);
    TH1D *h_RMS = new TH1D("h_RMS", "RMS del segnale;RMS [ns];Conteggi", Nbins_RMS, binmin_RMS, binmax_RMS);
    TH1D *h_dvdt = new TH1D("h_dvdt", "Slew rate;dV/dt [mV/ns];Conteggi", Nbins_dvdt, binmin_dvdt, binmax_dvdt);

    const int Nentries = tree->GetEntries();
    for(int i=0; i<Nentries; i++)
    {
        tree->GetEntry(i);
        double charge_fC = tree_area / R_ampli;
        h_carica->Fill(charge_fC);
        h_sigma_20->Fill(tree_cfd20_DUT - tree_cfd20_MCP);
        h_sigma_70->Fill(tree_cfd70_DUT - tree_cfd20_MCP);
        h_RMS->Fill(tree_rms);
        h_dvdt->Fill(tree_dvdt);
    }

    TCanvas *c1 = new TCanvas("c1", "Carica raccolta", 1800, 1600);
    c1->Divide(2, 2);

    c1->cd(1);
    h_carica->SetLineColor(kBlue);
    h_carica->SetLineWidth(1);
    h_carica->SetFillColorAlpha(kBlue, 0.3);
    h_carica->Draw();
    double mpv_guess = h_carica->GetBinCenter(h_carica->GetMaximumBin());
    double area_guess = Nentries * h_carica->GetBinWidth(1);
    double hmax_guess  = h_carica->GetMaximum();
    int bLow_guess  = h_carica->FindFirstBinAbove(hmax_guess/2.);
    int bHigh_guess = h_carica->FindLastBinAbove(hmax_guess/2.);
    double fwhm_guess = h_carica->GetBinCenter(bHigh_guess) - h_carica->GetBinCenter(bLow_guess);

                                                                                                    double xmin_carica = 0.55;
                                                                                                    double xmax_carica = 180;
    TF1 *fit_carica = new TF1("fit_carica", langaufun, xmin_carica, xmax_carica, 4);
    fit_carica->SetParameters(fwhm_guess/4., mpv_guess, area_guess, fwhm_guess/8.);
    fit_carica->SetLineColor(kRed);
    fit_carica->SetLineWidth(1);
    fit_carica->SetNpx(800);
    h_carica->Fit(fit_carica, "RQ");
    fit_carica->Draw("same");

    double charge_mpv = fit_carica->GetParameter(1);
    double charge_width = fit_carica->GetParameter(0);
    double charge_prob = fit_carica->GetProb();

    cout << "==================================================" << endl;
    cout << "Risultati fit carica raccolta:" << endl;
    cout << "   MPV = " << charge_mpv << " fC" << endl;
    cout << "   Width = " << charge_width << " fC" << endl;
    cout << "   p-value = " << charge_prob << endl;


    c1->cd(3);
    h_sigma_20->SetLineColor(kBlue);
    h_sigma_20->SetLineWidth(1);
    h_sigma_20->SetFillColorAlpha(kBlue, 0.3);
    h_sigma_20->Draw();
    double norm_guess = Nentries * h_sigma_20->GetBinWidth(1);
    double mean_guess = h_sigma_20->GetMean();
    double sigma_guess = h_sigma_20->GetRMS();

                                                                                            double xmin_sigma_20 = 0.3;
                                                                                            double xmax_sigma_20 = 1.5;
    TF1 *fit_sigma_20 = new TF1("fit_sigma_20", "gaus", xmin_sigma_20, xmax_sigma_20);
    fit_sigma_20->SetParameters(norm_guess, mean_guess, sigma_guess);
    fit_sigma_20->SetLineColor(kRed);
    fit_sigma_20->SetNpx(800);
    fit_sigma_20->SetLineWidth(1);
    h_sigma_20->Fit(fit_sigma_20, "RQ");
    fit_sigma_20->Draw("same");

    double sigma_20 = fit_sigma_20->GetParameter(2);
    double sigma_20_err = fit_sigma_20->GetParError(2);
    double sigma_20_prob = fit_sigma_20->GetProb();

    cout << "==================================================" << endl;
    cout << "Risultati fit risoluzione temporale (20%):" << endl;
    cout << "   Sigma = " << sigma_20 << " ns" << endl;
    cout << "   Sigma error = " << sigma_20_err << " ns" << endl;
    cout << "   p-value = " << sigma_20_prob << endl;

    c1->cd(4);
    h_sigma_70->SetLineColor(kBlue);
    h_sigma_70->SetLineWidth(1);
    h_sigma_70->SetFillColorAlpha(kBlue, 0.3);
    h_sigma_70->Draw();
    norm_guess = Nentries * h_sigma_70->GetBinWidth(1);
    mean_guess = h_sigma_70->GetMean();
    sigma_guess = h_sigma_70->GetRMS();

                                                                                            double xmin_sigma_70 = 0.5;
                                                                                            double xmax_sigma_70 = 2;  
    TF1 *fit_sigma_70 = new TF1("fit_sigma_70", "gaus", xmin_sigma_70, xmax_sigma_70);
    fit_sigma_70->SetParameters(norm_guess, mean_guess, sigma_guess);
    fit_sigma_70->SetLineColor(kRed);
    fit_sigma_70->SetLineWidth(1);
    h_sigma_70->Fit(fit_sigma_70, "RQ");
    fit_sigma_70->Draw("same");

    double sigma_70 = fit_sigma_70->GetParameter(2);
    double sigma_70_err = fit_sigma_70->GetParError(2);
    double sigma_70_prob = fit_sigma_70->GetProb();

    cout << "==================================================" << endl;
    cout << "Risultati fit risoluzione temporale (70%):" << endl;
    cout << "   Sigma = " << sigma_70 << " ns" << endl;
    cout << "   Sigma error = " << sigma_70_err << " ns" << endl;
    cout << "   p-value = " << sigma_70_prob << endl;

    c1->cd(2);
    h_RMS->SetLineColor(kBlue);
    h_RMS->SetLineWidth(1);
    h_RMS->SetFillColorAlpha(kBlue, 0.3);
    h_RMS->Draw();
    norm_guess = Nentries * h_RMS->GetBinWidth(1);
    mean_guess = h_RMS->GetMean();
    sigma_guess = h_RMS->GetRMS();

                                                                                            double xmin_RMS = 1;
                                                                                            double xmax_RMS = 8;  
    TF1 *fit_RMS = new TF1("fit_RMS", "gaus", xmin_RMS, xmax_RMS);
    fit_RMS->SetParameters(norm_guess, mean_guess, sigma_guess);
    fit_RMS->SetLineColor(kRed);
    fit_RMS->SetLineWidth(1);
    h_RMS->Fit(fit_RMS, "RQ");
    fit_RMS->Draw("same");

    double rms = fit_RMS->GetParameter(1);
    double rms_err = fit_RMS->GetParameter(2);
    double rms_prob = fit_RMS->GetProb();

    cout << "==================================================" << endl;
    cout << "Risultati fit RMS del segnale:" << endl;
    cout << "   RMS = " << rms << " ns" << endl;
    cout << "   RMS error = " << rms_err << " ns" << endl;
    cout << "   p-value = " << rms_prob << endl;


    TCanvas *c4 = new TCanvas("c4", "Slew rate", 900, 800);
    h_dvdt->SetLineColor(kBlue);
    h_dvdt->SetLineWidth(1);
    h_dvdt->SetFillColorAlpha(kBlue, 0.3);
    h_dvdt->Draw();
    mpv_guess = h_dvdt->GetBinCenter(h_dvdt->GetMaximumBin());
    area_guess = Nentries * h_dvdt->GetBinWidth(1);
    hmax_guess  = h_dvdt->GetMaximum();
    bLow_guess  = h_dvdt->FindFirstBinAbove(hmax_guess/2.);
    bHigh_guess = h_dvdt->FindLastBinAbove(hmax_guess/2.);
    fwhm_guess = h_dvdt->GetBinCenter(bHigh_guess) - h_dvdt->GetBinCenter(bLow_guess);

                                                                                            double xmin_dvdt = 0;
                                                                                            double xmax_dvdt = 500;  
    TF1 *fit_dvdt = new TF1("fit_dvdt", langaufun, xmin_dvdt, xmax_dvdt, 4);
    fit_dvdt->SetParameters(fwhm_guess/4., mpv_guess, area_guess, fwhm_guess/4.);

    //fit_dvdt->SetParLimits(3, fwhm_guess/4, fwhm_guess); // Limiti per il parametro 3 (sigma) del fit
    fit_dvdt->SetParLimits(0,0,1000);
    fit_dvdt->SetLineColor(kRed);
    fit_dvdt->SetLineWidth(1);
    h_dvdt->Fit(fit_dvdt, "RQ");
    fit_dvdt->Draw("same");

    double dvdt = fit_dvdt->GetParameter(1);
    double dvdt_err = fit_dvdt->GetParameter(0);
    double dvdt_prob = fit_dvdt->GetProb();

    cout << "==================================================" << endl;
    cout << "Risultati fit slew rate:" << endl;
    cout << "   dV/dt = " << dvdt << " mV/ns" << endl;
    cout << "   dV/dt error = " << dvdt_err << " mV/ns" << endl;
    cout << "   p-value = " << dvdt_prob << endl;
    

    int fluence_value;
    if(fluence == "New")    
        fluence_value = 0;
    else
        fluence_value = stoi(fluence);

    if((charge_prob < 0.05 || sigma_20_prob < 0.05 || sigma_70_prob < 0.05 || rms_prob < 0.05 || dvdt_prob < 0.05) && !force_fit)
    {
        cout << "==================================================" << endl << endl;
        cout << "ATTENZIONE: uno o più fit falliti" << endl << endl;
        if (charge_prob < 0.05) cout << "Fit carica raccolta fallito" << endl;
        if (sigma_20_prob < 0.05) cout << "Fit risoluzione temporale (20%) fallito" << endl;
        if (sigma_70_prob < 0.05) cout << "Fit risoluzione temporale (70%) fallito" << endl;
        if (rms_prob < 0.05) cout << "Fit RMS del segnale fallito" << endl;
        if (dvdt_prob < 0.05) cout << "Fit slew rate fallito" << endl;
        cout << "==================================================" << endl << endl;
        string outputName = "Res_copy/Failed/" + Prod + "_Run" + to_string(Run) + "_" + to_string(biasVoltage) + "V_" + fluence + "VALORI_MANCANTI.txt";
        ofstream outputFile(outputName.c_str());
        outputFile << "Fit falliti" << endl;
        outputFile.close();
    }
    else
    {
        if(force_fit)
        {
            cout << "==================================================" << endl << endl;
            if (charge_prob < 0.05) cout << "Fit carica raccolta FORCED" << endl;
            if (sigma_20_prob < 0.05) cout << "Fit risoluzione temporale (20%) FORCED" << endl;
            if (sigma_70_prob < 0.05) cout << "Fit risoluzione temporale (70%) FORCED" << endl;
            if (rms_prob < 0.05) cout << "Fit RMS del segnale FORCED" << endl;
            if (dvdt_prob < 0.05) cout << "Fit slew rate FORCED" << endl;
            cout << "==================================================" << endl << endl;
        }
        string outputName = "Res_copy/" + Prod + "_Run" + to_string(Run) + "_" + to_string(biasVoltage) + "V_" + fluence + ".txt";
        ofstream outputFile(outputName.c_str());
        outputFile << "Voltage " << biasVoltage << endl;
        outputFile << "Fluence " << fluence_value << endl;
        outputFile << "ChargeMPV " << charge_mpv << endl;
        outputFile << "ChargeWidth " << charge_width << endl;
        outputFile << "ChargeProb " << charge_prob << endl;
        outputFile << "Sigma20 " << sigma_20 << endl;
        outputFile << "Sigma20Err " << sigma_20_err << endl;
        outputFile << "Sigma20Prob " << sigma_20_prob << endl;
        outputFile << "Sigma70 " << sigma_70 << endl;
        outputFile << "Sigma70Err " << sigma_70_err << endl;
        outputFile << "Sigma70Prob " << sigma_70_prob << endl;
        outputFile << "RMS " << rms << endl;
        outputFile << "RMSErr " << rms_err << endl;
        outputFile << "RMSProb " << rms_prob << endl;
        outputFile << "dVdt " << dvdt << endl;
        outputFile << "dVdtErr " << dvdt_err << endl;
        outputFile << "dVdtProb " << dvdt_prob << endl;
        outputFile << "==================================================" << endl;
        outputFile << "Nbins_carica " << Nbins_carica << endl;
        outputFile << "Binmin_carica " << binmin_carica << endl;
        outputFile << "Binmax_carica " << binmax_carica << endl;
        outputFile << "Nbins_sigma_20 " << Nbins_sigma_20 << endl;
        outputFile << "Binmin_sigma_20 " << binmin_sigma_20 << endl;
        outputFile << "Binmax_sigma_20 " << binmax_sigma_20 << endl;
        outputFile << "Nbins_sigma_70 " << Nbins_sigma_70 << endl;
        outputFile << "Binmin_sigma_70 " << binmin_sigma_70 << endl;
        outputFile << "Binmax_sigma_70 " << binmax_sigma_70 << endl;
        outputFile << "Nbins_RMS " << Nbins_RMS << endl;
        outputFile << "Binmin_RMS " << binmin_RMS << endl;
        outputFile << "Binmax_RMS " << binmax_RMS << endl;
        outputFile << "Nbins_dvdt " << Nbins_dvdt << endl;
        outputFile << "Binmin_dvdt " << binmin_dvdt << endl;
        outputFile << "Binmax_dvdt " << binmax_dvdt << endl;
        outputFile << "==================================================" << endl;
        outputFile << "xmin_carica " << xmin_carica << endl;
        outputFile << "xmax_carica " << xmax_carica << endl;
        outputFile << "xmin_sigma_20 " << xmin_sigma_20 << endl;
        outputFile << "xmax_sigma_20 " << xmax_sigma_20 << endl;
        outputFile << "xmin_sigma_70 " << xmin_sigma_70 << endl;
        outputFile << "xmax_sigma_70 " << xmax_sigma_70 << endl;
        outputFile << "xmin_RMS " << xmin_RMS << endl;
        outputFile << "xmax_RMS " << xmax_RMS << endl;
        outputFile << "xmin_dvdt " << xmin_dvdt << endl;
        outputFile << "xmax_dvdt " << xmax_dvdt << endl;

        outputFile.close();
    }

    TCanvas *c67 = new TCanvas("c67", "Carica raccolta", 1800, 600);
    c67->Divide(2, 1);
    gStyle->SetOptStat(0);

    c67->cd(1);
    h_RMS->GetXaxis()->SetTitle("Nrms [mV]");
    h_RMS->GetYaxis()->SetTitle("Conteggi");
    h_RMS->SetTitle("Distribuzione del rumore");
    h_RMS->Draw();
    h_RMS->GetXaxis()->SetRangeUser(0, 5);
    
    c67->cd(2);
    h_dvdt->GetXaxis()->SetTitle("dV/dt [mV/ns]");
    h_dvdt->GetYaxis()->SetTitle("Conteggi");
    h_dvdt->SetTitle("Distribuzione dello slew rate");
    h_dvdt->Draw();

}


double langaufun(double *x, double *par)
{
 
   //Fit parameters:
   //par[0]=Width (scale) parameter of Landau density
   //par[1]=Most Probable (MP, location) parameter of Landau density
   //par[2]=Total area (integral -inf to inf, normalization constant)
   //par[3]=Width (sigma) of convoluted Gaussian function
   //
   //In the Landau distribution (represented by the CERNLIB approximation),
   //the maximum is located at x=-0.22278298 with the location parameter=0.
   //This shift is corrected within this function, so that the actual
   //maximum is identical to the MP parameter.
 
      // Numeric constants
      double invsq2pi = 0.3989422804014;   // (2 pi)^(-1/2)
      double mpshift  = -0.22278298;       // Landau maximum location
 
      // Control constants
      double np = 100.0;      // number of convolution steps
      double sc =   5.0;      // convolution extends to +-sc Gaussian sigmas
 
      // Variables
      double xx;
      double mpc;
      double fland;
      double sum = 0.0;
      double xlow,xupp;
      double step;
      double i;
 
 
      // MP shift correction
      mpc = par[1] - mpshift * par[0];
 
      // Range of convolution integral
      xlow = x[0] - sc * par[3];
      xupp = x[0] + sc * par[3];
 
      step = (xupp-xlow) / np;
 
      // Convolution integral of Landau and Gaussian by sum
      for(i=1.0; i<=np/2; i++) {
         xx = xlow + (i-.5) * step;
         fland = TMath::Landau(xx,mpc,par[0]) / par[0];
         sum += fland * TMath::Gaus(x[0],xx,par[3]);
 
         xx = xupp - (i-.5) * step;
         fland = TMath::Landau(xx,mpc,par[0]) / par[0];
         sum += fland * TMath::Gaus(x[0],xx,par[3]);
      }
 
      return (par[2] * step * sum * invsq2pi / par[3]);
}