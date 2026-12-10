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
#include <TLegend.h>

double sigmaMCP = 15.;
double sigmaMCPErr = 1.;

using namespace std;

void rivelatore()
{

    vector<double> Vbias;
    vector<string> Vbias_str;
    
    string fluence = "15e15";
    string Prod = "HPK";
    int Run = 19;

    if(Prod == "FBK")
    {
        if(fluence == "New")
        {
            Vbias =     { 120,   130,   140,   150,   160,   170,   180,   190,   200,   210,   220};
            Vbias_str = {"120", "130", "140", "150", "160", "170", "180", "190", "200", "210", "220"};
        }
        else
        {
            Vbias =     { 300,   350,   400,   450,   500,   525,   550,   575,   600};
            Vbias_str = {"300", "350", "400", "450", "500", "525", "550", "575", "600"};
        }
    }
    else
    {
        switch(Run)
        {
            case 1:
                Vbias =     { 130,  140,  150,  160,  170,  180,  190,  200};
                Vbias_str = {"130","140","150","160","170","180","190","200"};
                break;
            case 2:
                Vbias =     { 120,  130,  140,  150,  160,  170,  180,  190,  200};
                Vbias_str = {"120","130","140","150","160","170","180","190","200"};
                break;
            case 3:
                Vbias =     { 120,  130,  140,  150,  160,  170,  180,  190,  200};
                Vbias_str = {"120","130","140","150","160","170","180","190","200"};
                break;
            case 6:
                Vbias =     { 120,  130,  140,  150,  160,  170,  180,  190,  200,  210};
                Vbias_str = {"120","130","140","150","160","170","180","190","200","210"};
                break;
            case 9:
                Vbias =     { 300,  350,  400,  450,  500,  525,  550,  575,  600,  605};
                Vbias_str = {"300","350","400","450","500","525","550","575","600","605"};
                break;
            case 10:
                Vbias =     { 300,  350,  400,  500,  525,  550,  575,  600,  605};
                Vbias_str = {"300","350","400","500","525","550","575","600","605"};
                break;
            case 11:
                Vbias =     { 300,  350,  400,  450,  500,  550,  575,  600,  605};
                Vbias_str = {"300","350","400","450","500","550","575","600","605"};
                break;
            case 14:
                Vbias =     { 300,  350,  400,  450,  500,  525,  550,  575,  600,  605};
                Vbias_str = {"300","350","400","450","500","525","550","575","600","605"};
                break;
            case 15:
                Vbias =     { 300,  350,  400,  450,  500,  525,  550,  575,  600};
                Vbias_str = {"300","350","400","450","500","525","550","575","600"};
                break;
            case 17:
                Vbias =     { 300,  350,  400,  450,  500,  525,  550,  575,  600};
                Vbias_str = {"300","350","400","450","500","525","550","575","600"};
                break;
            case 18:
                Vbias =     { 300,  350,  400,  450,  500,  525,  550,  575,  600};
                Vbias_str = {"300","350","400","450","500","525","550","575","600"};
                break;
            case 19:
                Vbias =     { 300,  350,  400,  450,  500,  525,  550,  575,  600};
                Vbias_str = {"300","350","400","450","500","525","550","575","600"};
                break;
        }
    }

    double fluence_value;
    if(fluence == "New") fluence_value = 0;
    else fluence_value = stoi(fluence);
    string fluenceprint = fluence;
    if(fluence == "New") fluenceprint = "0";

    vector<double> Charge, ChargeErr;
    vector<double> Sigma20, Sigma20Err;
    vector<double> Sigma20_DUT, Sigma20_DUTErr;
    vector<double> Sigma70, Sigma70Err;
    vector<double> Sigma70_DUT, Sigma70_DUTErr;
    vector<double> RMS, RMSErr;
    vector<double> SlewRate, SlewRateErr;
    vector<double> SigmaJitter, SigmaJitterErr;
    vector<double> SigmaLandau20, SigmaLandau20Err;
    vector<double> SigmaLandau70, SigmaLandau70Err;

    for(int i=0;i<Vbias.size();i++)
    {
        string filename = "Risultati/" + Prod + "_Run" + to_string(Run) + "_" + Vbias_str[i] + "V_" + fluence;

        ifstream file(Form("%s.txt", filename.c_str()));
        if(!file.is_open())
        {
            cerr << "Error opening file: " << filename << endl;
            return;
        }

        string line, key;
        double value;

        while(getline(file, line))
        {
            istringstream iss(line);
            if (!(iss >> key >> value)) continue; 
            if     (key == "ChargeMPV")     Charge.push_back(value);                // fC
            else if(key == "ChargeWidth")   ChargeErr.push_back(value);             // fC
            else if(key == "Sigma20")       Sigma20.push_back(value*1000.);         // ps
            else if(key == "Sigma20Err")    Sigma20Err.push_back(value*1000.);      // ps
            else if(key == "Sigma70")       Sigma70.push_back(value*1000.);         // ps
            else if(key == "Sigma70Err")    Sigma70Err.push_back(value*1000.);      // ps
            else if(key == "RMS")           RMS.push_back(value);                   // mV
            else if(key == "RMSErr")        RMSErr.push_back(value);                // mV
            else if(key == "dVdt")          SlewRate.push_back(value);              // mV/ns
            else if(key == "dVdtErr")       SlewRateErr.push_back(value);           // mV/ns
        }
        file.close();

        double s20dut = sqrt(pow(Sigma20.back(),2) - pow(sigmaMCP,2));
        double s20dutErr = sqrt(pow(Sigma20.back()*Sigma20Err.back(),2) + pow(sigmaMCP*sigmaMCPErr,2)) / s20dut;
    
        double s70dut = sqrt(pow(Sigma70.back(),2) - pow(sigmaMCP,2));
        double s70dutErr = sqrt(pow(Sigma70.back()*Sigma70Err.back(),2) + pow(sigmaMCP*sigmaMCPErr,2)) / s70dut;

        double sJitter = RMS.back() / SlewRate.back() * 1000.;
        double sJitterErr = sJitter * sqrt(pow(RMSErr.back()/RMS.back(),2) + pow(SlewRateErr.back()/SlewRate.back(),2));

        double sLandau20 = sqrt(pow(s20dut,2) - pow(sJitter,2));
        double sLandau20Err = sqrt(pow(s20dut*s20dutErr,2) + pow(sJitter*sJitterErr,2)) / sLandau20;

        double sLandau70 = sqrt(pow(s70dut,2) - pow(sJitter,2));
        double sLandau70Err = sqrt(pow(s70dut*s70dutErr,2) + pow(sJitter*sJitterErr,2)) / sLandau70;


        Sigma20_DUT.push_back(s20dut);                                              // ps
        Sigma20_DUTErr.push_back(s20dutErr);                                        // ps

        Sigma70_DUT.push_back(s70dut);                                              // ps
        Sigma70_DUTErr.push_back(s70dutErr);                                        // ps

        SigmaJitter.push_back(sJitter);                                             // ps
        SigmaJitterErr.push_back(sJitterErr);                                       // ps

        SigmaLandau20.push_back(sLandau20);                                         // ps
        SigmaLandau20Err.push_back(sLandau20Err);                                   // ps

        SigmaLandau70.push_back(sLandau70);                                         // ps
        SigmaLandau70Err.push_back(sLandau70Err);                                   // ps
    }

    TCanvas *c1 = new TCanvas("c1","c1",1200,800);
    TGraphErrors *gCharge = new TGraphErrors(Vbias.size(), &Vbias[0], &Charge[0], nullptr, &ChargeErr[0]);
    gCharge->SetName("gCharge");
    gCharge->SetTitle(Form("\\text{Carica vs V}_\\text{bias};#left|\\text{V}_\\text{bias}#right|\\text{ [V]};Carica [fC]"));
    gCharge->SetMarkerStyle(20);
    gCharge->SetMarkerColor(kBlack);
    gCharge->SetLineColor(kBlack);
    gCharge->Draw("AP");


    TLegend *leg = new TLegend(0.1,0.75,0.4,0.9);
    leg->SetTextSize(0.03);


    TF1 *fCharge = new TF1("fCharge","pol1 + exp([2]+[3]*x) ",Vbias.front()*0.9,Vbias.back()*1.1);
    fCharge->SetParLimits(1,0.,100.);
    fCharge->SetParameter(1,0.001);
    fCharge->SetParLimits(3,0.,100.);
    fCharge->SetParameter(3,0.001);
    fCharge->SetLineWidth(2);
    fCharge->SetLineColor(kBlue);
    gCharge->Fit(fCharge,"R");
    leg->AddEntry(fCharge,Form("Fit Q(V)"),"l");


    TF1 *fChargeExp = new TF1("fChargeExp","exp([0]+[1]*x) ",Vbias.front()*0.9,Vbias.back()*1.1);
    fChargeExp->SetLineWidth(2);
    fChargeExp->SetLineColor(kRed);
    fChargeExp->SetLineStyle(2);
    fChargeExp->SetParameters(fCharge->GetParameter(2),fCharge->GetParameter(3));
    fChargeExp->Draw("SAME");
    leg->AddEntry(fChargeExp,Form("Contributo esponenziale"),"l");

    TF1 *fChargePol = new TF1("fChargePol","pol1",Vbias.front()*0.9,Vbias.back()*1.1);
    fChargePol->SetLineWidth(2);
    fChargePol->SetLineColor(kGreen+2);
    fChargePol->SetLineStyle(2);
    fChargePol->SetParameters(fCharge->GetParameter(0),fCharge->GetParameter(1));
    fChargePol->Draw("SAME");
    leg->AddEntry(fChargePol,Form("Contributo lineare"),"l");
    leg->Draw("SAME");

    gCharge->GetYaxis()->SetRangeUser(0., Charge.back()*1.2);

    c1->SaveAs(Form("curveqv/%s_Run%d_%s.tex", Prod.c_str(), Run, fluence.c_str()));


    ofstream txtout(Form("curveqv/%s_Run%d_%s.txt", Prod.c_str(), Run, fluence.c_str()));

    cout << "\\hline" << endl;
    cout << "Produttore & " << Prod << "\\\\\n";
    cout << "Run & " << Run << "\\\\\n";
    cout << "Fluenza [$\\text{n}_\\text{eq}$/$\\unit{\\cm^2}$] & $" << fluenceprint << "$\\\\\n";
    cout << "\\hline" << endl;
    cout << "$p_0$ [fC] & $" << fCharge->GetParameter(0) << " \\pm " << fCharge->GetParError(0) << "$\\\\\n";
    cout << "$p_1$ [fC/V] & $" << fCharge->GetParameter(1) << " \\pm " << fCharge->GetParError(1) << "$\\\\\n";
    cout << "$p_2$ [$\\ln\\left(\\text{fC}\\right)$] & $" << fCharge->GetParameter(2) << " \\pm " << fCharge->GetParError(2) << "$\\\\\n";
    cout << "$p_3$ [$\\ln\\left(\\text{fC/V}\\right)$] & $" << fCharge->GetParameter(3) << " \\pm " << fCharge->GetParError(3) << "$\\\\\n";
    cout << "\\hline" << endl;
    cout << "P-value & $" << fCharge->GetProb() << "$\\\\\n";
    cout << "\\hline" << endl;

    txtout << "\\hline" << endl;
    txtout << "Produttore & " << Prod << "\\\\\n";
    txtout << "Run & " << Run << "\\\\\n";
    txtout << "Fluenza [$\\text{n}_\\text{eq}$/$\\unit{\\cm^2}$] & $" << fluenceprint << "$\\\\\n";
    txtout << "\\hline" << endl;
    txtout << "$p_0$ [fC] & $" << fCharge->GetParameter(0) << " \\pm " << fCharge->GetParError(0) << "$\\\\\n";
    txtout << "$p_1$ [fC/V] & $" << fCharge->GetParameter(1) << " \\pm " << fCharge->GetParError(1) << "$\\\\\n";
    txtout << "$p_2$ [$\\ln\\left(\\text{fC}\\right)$] & $" << fCharge->GetParameter(2) << " \\pm " << fCharge->GetParError(2) << "$\\\\\n";
    txtout << "$p_3$ [$\\ln\\left(\\text{fC/V}\\right)$] & $" << fCharge->GetParameter(3) << " \\pm " << fCharge->GetParError(3) << "$\\\\\n";
    txtout << "\\hline" << endl;
    txtout << "P-value & $" << fCharge->GetProb() << "$\\\\\n";
    txtout << "\\hline" << endl;

/*
    double V8 = fCharge->GetX(8.,Vbias.front()*0.9,Vbias.back()*1.1);
    double V15 = fCharge->GetX(15.,Vbias.front()*0.9,Vbias.back()*1.1);
    double qOp, Vop;

    if(fluence == "New")
    {
        cout << "Vbias for 8 fC:        " << V8 << " V" << endl;
        cout << "Vbias for 15 fC (Vop): " << V15 << " V" << endl;
        qOp = 15.;
        Vop = V15;
    }
    else
    {
        cout << "Vbias for 8 fC (Vop): " << V8 << " V" << endl;
        cout << "Vbias for 15 fC:      " << V15 << " V" << endl;
        qOp = 8.;
        Vop = V8;
    }  
 

    TGraph *gVop = new TGraph(1, &Vop, &qOp);
    gVop->SetName("gVop");
    gVop->SetMarkerStyle(29);
    gVop->SetMarkerColor(kRed);
    gVop->SetMarkerSize(1.5);
    gVop->Draw("P SAME");

    TCanvas *c2 = new TCanvas("c2","c2",1200,600);
    c2->Divide(2,1);
    c2->cd(1);
    TGraphErrors *gSigma20DUT = new TGraphErrors(Vbias.size(), &Vbias[0], &Sigma20_DUT[0], nullptr, &Sigma20_DUTErr[0]);
    gSigma20DUT->SetName("gSigma20DUT");
    gSigma20DUT->SetTitle(Form("Sigma20 DUT vs Vbias #left(#Phi = %s n_{eq}/cm^{2}#right);Vbias [V];#sigma_{20 DUT} [ps]", fluenceprint.c_str()));
    gSigma20DUT->SetMarkerStyle(20);
    gSigma20DUT->SetMarkerColor(kBlack);
    gSigma20DUT->SetLineColor(kBlack);
    gSigma20DUT->Draw("AP");

    c2->cd(2);
    TGraphErrors *gSigma70DUT = new TGraphErrors(Vbias.size(), &Vbias[0], &Sigma70_DUT[0], nullptr, &Sigma70_DUTErr[0]);
    gSigma70DUT->SetName("gSigma70DUT");
    gSigma70DUT->SetTitle(Form("Sigma70 DUT vs Vbias #left(#Phi = %s n_{eq}/cm^{2}#right);Vbias [V];#sigma_{70 DUT} [ps]", fluenceprint.c_str()));
    gSigma70DUT->SetMarkerStyle(20);
    gSigma70DUT->SetMarkerColor(kBlack);
    gSigma70DUT->SetLineColor(kBlack);
    gSigma70DUT->Draw("AP");

    TCanvas *c3 = new TCanvas("c3","c3",1200,800);
    TGraphErrors *gSigmaJitter = new TGraphErrors(Vbias.size(), &Vbias[0], &SigmaJitter[0], nullptr, &SigmaJitterErr[0]);
    gSigmaJitter->SetName("gSigmaJitter");
    gSigmaJitter->SetTitle(Form("SigmaJitter vs Vbias #left(#Phi = %s n_{eq}/cm^{2}#right);Vbias [V];#sigma_{Jitter} [ps]", fluenceprint.c_str()));
    gSigmaJitter->SetMarkerStyle(20);
    gSigmaJitter->SetMarkerColor(kBlack);
    gSigmaJitter->SetLineColor(kBlack);
    gSigmaJitter->Draw("AP");

    TCanvas *c4 = new TCanvas("c4","c4",1200,600);
    c4->Divide(2,1);
    c4->cd(1);
    TGraphErrors *gSigmaLandau20 = new TGraphErrors(Vbias.size(), &Vbias[0], &SigmaLandau20[0], nullptr, &SigmaLandau20Err[0]);
    gSigmaLandau20->SetName("gSigmaLandau20");
    gSigmaLandau20->SetTitle(Form("SigmaLandau20 vs Vbias #left(#Phi = %s n_{eq}/cm^{2}#right);Vbias [V];#sigma_{Landau20} [ps]", fluenceprint.c_str()));
    gSigmaLandau20->SetMarkerStyle(20);
    gSigmaLandau20->SetMarkerColor(kBlack);
    gSigmaLandau20->SetLineColor(kBlack);
    gSigmaLandau20->Draw("AP");

    c4->cd(2);
    TGraphErrors *gSigmaLandau70 = new TGraphErrors(Vbias.size(), &Vbias[0], &Sigma70_DUT[0], nullptr, &SigmaLandau70Err[0]);
    gSigmaLandau70->SetName("gSigmaLandau70");
    gSigmaLandau70->SetTitle(Form("SigmaLandau70 DUT vs Vbias #left(#Phi = %s n_{eq}/cm^{2}#right);Vbias [V];#sigma_{Landau70} [ps]", fluenceprint.c_str()));
    gSigmaLandau70->SetMarkerStyle(20);
    gSigmaLandau70->SetMarkerColor(kBlack);
    gSigmaLandau70->SetLineColor(kBlack);
    gSigmaLandau70->Draw("AP");

    string outfilename = "Risultati/" + Prod + "_Run" + to_string(Run) + "_" + fluence;
    TFile OutputFile(Form("%s.root", outfilename.c_str()), "RECREATE");

    OutputFile.WriteTObject(gCharge);
    OutputFile.WriteTObject(fCharge);
    OutputFile.WriteTObject(gVop);
    OutputFile.WriteTObject(gSigma20DUT);
    OutputFile.WriteTObject(gSigma70DUT);
    OutputFile.WriteTObject(gSigmaJitter);
    OutputFile.WriteTObject(gSigmaLandau20);
    OutputFile.WriteTObject(gSigmaLandau70);

    //Invertire per trovare Vop
*/
}