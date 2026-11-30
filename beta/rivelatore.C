#include <iostream>
#include <iomanip>
#include <fstream>
#include <sstream>

#include <TH1D.h>
#include <TCanvas.h>
#include <TGraphErrors.h>
#include <TF1.h>
#include <TMultiGraph.h>
#include <TStyle.h>
#include <TLegend.h>

using namespace std;

void rivelatore()
{
    double sigmaMCP = 15.;
    double sigmaMCPErr = 1.;

    vector<double> Vbias;
    vector<string> Vbias_str;
    
    string fluence = "New";
    string Prod = "FBK";
    int Run = 5;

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
        string filename = "Risultati/" + Prod + "_Run" + to_string(Run) + "_" + Vbias_str[i] + "V_" + fluence + ".txt";

        ifstream file(filename);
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
    gCharge->SetTitle(Form("Charge vs Vbias #left(#Phi = %s n_{eq}/cm^{2}#right);Vbias [V];Charge [fC]", fluenceprint.c_str()));
    gCharge->SetMarkerStyle(20);
    gCharge->SetMarkerColor(kBlue);
    gCharge->SetLineColor(kBlue);
    gCharge->Draw("AP");

    TF1 *fCharge = new TF1("fCharge","pol1 + exp([2]+[3]*x) ",Vbias.front()*0.9,Vbias.back()*1.1);
    fCharge->SetLineWidth(2);
    fCharge->SetLineColor(kRed);
    gCharge->Fit(fCharge,"RQ");

    //Invertire per trovare Vop
}