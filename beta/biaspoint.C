#include <iostream>
#include <vector>
#include <string>
#include <iomanip>

#include <TFile.h>
#include <TCanvas.h>
#include <TGraphErrors.h>
#include <TF1.h>
#include <TAxis.h>
#include <TMultiGraph.h>
#include <TLegend.h>

using namespace std;

void biaspoint()
{

    vector<int> runs_FBK = {4, 5, 8, 16, 7, 12};
    vector<int> runs_HPK = {1, 2, 3, 6, 9, 10, 17, 18, 11, 14, 15, 19};

    vector<string> fluences = {"New", "1e15", "15e15"};

    for(int i=0;i<6;i++)
    {
        int fluenceindex = i/2;
        TFile *inputFileFBK = new TFile(("Risultati/FBK_Run" + to_string(runs_FBK[i]) + "_" + fluences[fluenceindex] + ".root").c_str(), "READ"); 
        TF1* og_function = (TF1*)inputFileFBK->Get("fCharge");
        og_function->SetName(("fCharge_Run" + to_string(runs_FBK[i]) + "_FBK_old").c_str());
        string newname = "fCharge_Run" + to_string(runs_FBK[i]) + "_FBK";
        TF1 *new_function = new TF1(newname.c_str(),"pol1 + exp([2]+[3]*x) ",0,1200);
        new_function->SetParameters(og_function->GetParameter(0), og_function->GetParameter(1), og_function->GetParameter(2), og_function->GetParameter(3));

        //cout << fixed << "FBK Run " << setw(2) << runs_FBK[i] << "   ---  08 fC: " << setw(9) << setprecision(5) << new_function->GetX(8) << "   ---  15 fC: " << setw(9) << setprecision(5) << new_function->GetX(15) << "   ---  Fluence " << fluences[fluenceindex];
        //cout << endl;

        cout << "FBK Run $" << runs_FBK[i] << "$ & " << fluences[fluenceindex] << " & $" <<  new_function->GetX(8.,35,1200) << "$ & $" << new_function->GetX(15.,35,1200) << "$ & \\hl{AA} \\\\" << endl;
    }

    for(int i=0;i<12;i++)
    {
        int fluenceindex = i/4;
        TFile *inputFileHPK = new TFile(("Risultati/HPK_Run" + to_string(runs_HPK[i]) + "_" + fluences[fluenceindex] + ".root").c_str(), "READ"); 
        TF1* og_function = (TF1*)inputFileHPK->Get("fCharge");
        og_function->SetName(("fCharge_Run" + to_string(runs_HPK[i]) + "_HPK_old").c_str());
        string newname = "fCharge_Run" + to_string(runs_HPK[i]) + "_HPK";
        TF1 *new_function = new TF1(newname.c_str(),"pol1 + exp([2]+[3]*x) ",0,1200);
        new_function->SetParameters(og_function->GetParameter(0), og_function->GetParameter(1), og_function->GetParameter(2), og_function->GetParameter(3));

        //cout << fixed << "HPK Run " << setw(2) << runs_HPK[i] << "   ---  08 fC: " << setw(9) << setprecision(5) << new_function->GetX(8) << "   ---  15 fC: " << setw(9) << setprecision(5) << new_function->GetX(15) << "   ---  Fluence " << fluences[fluenceindex];
        //cout << endl;

        cout << "HPK Run $" << runs_HPK[i] << "$ & " << fluences[fluenceindex] << " & $" <<  new_function->GetX(8.,35,1200) << "$ & $" << new_function->GetX(15.,35,1200) << "$ & \\hl{AA} \\\\" << endl;

    }

    cout << "\n=====================================\n\n";

    for(int i=0;i<6;i++)
    {
        int fluenceindex = i/2;
        TFile *inputFileFBK = new TFile(("Risultati/FBK_Run" + to_string(runs_FBK[i]) + "_" + fluences[fluenceindex] + ".root").c_str(), "READ"); 
        TF1* og_function = (TF1*)inputFileFBK->Get("fCharge");
        og_function->SetName(("fCharge_Run" + to_string(runs_FBK[i]) + "_FBK_old").c_str());
        string newname = "fCharge_Run" + to_string(runs_FBK[i]) + "_FBK";
        TF1 *new_function = new TF1(newname.c_str(),"pol1 + exp([2]+[3]*x) ",0,1200);
        new_function->SetParameters(og_function->GetParameter(0), og_function->GetParameter(1), og_function->GetParameter(2), og_function->GetParameter(3));

        double V8 = new_function->GetX(8.,35,1200);
        double V15 = new_function->GetX(15.,35,1200);

        bool isOk = false;

        if(fluences[fluenceindex] == "New")
        {
            if(V15 < 190) isOk = true;
        }
        else
        {
            if(V8 < 600) isOk = true;
        }
        
        string message = isOk? " ---     Ok " : " --- Not Ok ";

        cout << fixed << "FBK Run " << setw(2) << runs_FBK[i] << message << "--- Fluence " << fluences[fluenceindex] << endl;
    }

    for(int i=0;i<12;i++)
    {
        int fluenceindex = i/4;
        TFile *inputFileHPK = new TFile(("Risultati/HPK_Run" + to_string(runs_HPK[i]) + "_" + fluences[fluenceindex] + ".root").c_str(), "READ"); 
        TF1* og_function = (TF1*)inputFileHPK->Get("fCharge");
        og_function->SetName(("fCharge_Run" + to_string(runs_HPK[i]) + "_HPK_old").c_str());
        string newname = "fCharge_Run" + to_string(runs_HPK[i]) + "_HPK";
        TF1 *new_function = new TF1(newname.c_str(),"pol1 + exp([2]+[3]*x) ",0,1200);
        new_function->SetParameters(og_function->GetParameter(0), og_function->GetParameter(1), og_function->GetParameter(2), og_function->GetParameter(3));

        double V8 = new_function->GetX(8.,35,1200);
        double V15 = new_function->GetX(15.,35,1200);

        bool isOk = false;

        if(fluences[fluenceindex] == "New")
        {
            if(V15 < 180) isOk = true;
        }
        else
        {
            if(V8 < 605) isOk = true;
        }
        
        string message = (isOk) ? " ---     Ok " : " --- Not Ok ";

        cout << fixed << "HPK Run " << setw(2) << runs_HPK[i] << message << "--- Fluence " << fluences[fluenceindex] << endl;
    }
}