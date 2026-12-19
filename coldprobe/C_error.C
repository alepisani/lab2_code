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

void C_error()
{
    string filename = "CV_data.root";
    TFile *file = new TFile(filename.c_str(), "READ");

    double v, c, v_err, c_err;
    vector<double> C_vec;
    TTree *inputTree = (TTree *)file->Get("CV_PiN_25C_new");
    inputTree->SetBranchAddress("V", &v);
    inputTree->SetBranchAddress("C", &c);
    inputTree->SetBranchAddress("V_err", &v_err);
    inputTree->SetBranchAddress("C_err", &c_err);
    
    double mean = 0.;
    int count = 0;
    for(int i=0; i<inputTree->GetEntries(); i++)
    {
        inputTree->GetEntry(i);
        if(v > 20)
        {
            C_vec.push_back(c);
            mean += c;
            count++;
        }
    }
    mean /= (double)count;

    cout << "Number of entries with V > 20: " << count << endl;

    double rms = 0.;
    for(int i=0;i<count;i++)
        rms += (C_vec[i] - mean) * (C_vec[i] - mean);
    
    rms = sqrt(rms / (double)count);
    cout << "RMS of capacitance at full depletion: " << rms << endl;
    
}