#include <iostream>
#include <fstream>
#include <vector>
#include <string>

#include <TCanvas.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TMultiGraph.h>
#include <TLegend.h>
#include <TAxis.h>
#include <TStyle.h>
#include <TFile.h>
#include <TTree.h>
#include <TBranch.h>
#include <TF1.h>
#include <TH1D.h>

using namespace std;

void I_error()
{
    string filename = "IV_data.root";
    TFile *file = new TFile(filename.c_str(), "READ");
    TTree *inputtree = (TTree *)file->Get("IV_PiN_New");

    vector<double> *V=nullptr, *I=nullptr, *V_err=nullptr, *I_err=nullptr;
    double T;

    inputtree->SetBranchAddress("T", &T);
    inputtree->SetBranchAddress("V", &V);
    inputtree->SetBranchAddress("I", &I);
    inputtree->SetBranchAddress("V_err", &V_err);
    inputtree->SetBranchAddress("I_err", &I_err);

    inputtree->GetEntry(8);

    double Imean = 0;
    for(int i=0; i<I->size(); i++)
    {
        Imean += I->at(i);
        //cout << "V = " << V->at(i) << endl;
    }
    Imean /= (double)I->size();

    double Irms = 0;
    for(int i=0; i<I->size(); i++)
        Irms += (I->at(i)-Imean) * (I->at(i)-Imean);
    Irms = sqrt(Irms / (double)I->size());

    cout << "RMS of current = " << Irms << endl;

}