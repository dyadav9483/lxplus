#include <iostream>
#include <vector>
#include <fstream>
#include <cmath>
#include "TChain.h"
#include "TFile.h"
#include "TH2D.h"
#include "TProfile.h"
#include "TMath.h"
#include "TString.h"

using namespace std;

void analyze_SP_Job(const vector<string>& fileList, int startIdx, int endIdx, TString outFile, ofstream& logFile) {
    TChain *tree = new TChain("tree");
    for (int i = startIdx; i < endIdx; ++i) {
        tree->Add(fileList[i].c_str());
    }

    if (tree->GetEntries() == 0) {
        cout << "!!! SKIPPING empty chunk: " << outFile << endl;
        delete tree;
        return;
    }

    // 1. Define the number of bins (Entries in array - 1)
const Int_t N_VNBIN = 65; 

// 2. Define the array (Cleaned of your string typos)
Double_t vnbinning[N_VNBIN+1] = {
    -6.5, -6.3, -6.1, -5.9, -5.7, -5.5, -5.3, -5.1, -4.9, -4.7, -4.5, -4.3, -4.1, 
    -3.9, -3.7, -3.5, -3.3, -3.1, -2.9, -2.7, -2.5, -2.3, -2.1, -1.9, -1.7, -1.5, 
    -1.3, -1.1, -0.9, -0.7, -0.5, -0.3, -0.1,  0.1,  0.3,  0.5,  0.7,  0.9,  1.1, 
     1.3,  1.5,  1.7,  1.9,  2.1,  2.3,  2.5,  2.7,  2.9,  3.1,  3.3,  3.5,  3.7, 
     3.9,  4.1,  4.3,  4.5,  4.7,  4.9,  5.1,  5.3,  5.5,  5.7,  5.9,  6.1,  6.3,  6.5
};
    
    int n;
    float phig[5000], etag[5000], massg[5000];
    tree->SetBranchAddress("n", &n);
    tree->SetBranchAddress("phig", phig);
    tree->SetBranchAddress("etag", etag);
    tree->SetBranchAddress("massg", massg);

    // RUTHLESS PHYSICS FIX: 50 signals per event to stabilize the framework validation
    const int nSignalEmbed = 50; 

    // --- PASS 1: RESOLUTION (3-Subevent Method) ---
    TString pNameAB = Form("pAB_%d", startIdx);
    TString pNameAC = Form("pAC_%d", startIdx);
    TString pNameBC = Form("pBC_%d", startIdx);

    TProfile *pAB = new TProfile(pNameAB, "", 1, 0, 1);
    TProfile *pAC = new TProfile(pNameAC, "", 1, 0, 1);
    TProfile *pBC = new TProfile(pNameBC, "", 1, 0, 1);

    for (Long64_t j = 0; j < tree->GetEntries(); j++) {
        tree->GetEntry(j);
        double QAx=0, QAy=0; int nA=0; // HF- (eta < -3)
        double QBx=0, QBy=0; int nB=0; // HF+ (eta > 3)
        double QCx=0, QCy=0; int nC=0; // Tracker (mid-eta)

        // Only use background particles for resolution to avoid signal bias
        for (int k = nSignalEmbed; k < n; k++) {
            double c2 = cos(2*phig[k]), s2 = sin(2*phig[k]);
            if (etag[k] < -3.0)           { QAx+=c2; QAy+=s2; nA++; }
            else if (etag[k] > 3.0)      { QBx+=c2; QBy+=s2; nB++; }
            else if (abs(etag[k]) < 0.75) { QCx+=c2; QCy+=s2; nC++; }
        }
        if (nA>0 && nB>0) pAB->Fill(0.5, (QAx*QBx + QAy*QBy)/(double(nA)*nB));
        if (nA>0 && nC>0) pAC->Fill(0.5, (QAx*QCx + QAy*QCy)/(double(nA)*nC));
        if (nB>0 && nC>0) pBC->Fill(0.5, (QBx*QCx + QBy*QCy)/(double(nB)*nC));
    }

    double res_sq = pAB->GetBinContent(1) * pAC->GetBinContent(1) / pBC->GetBinContent(1);
    double res_val = (res_sq > 0) ? sqrt(res_sq) : 0.0001; // Avoid div by zero

    delete pAB; delete pAC; delete pBC;

    // --- PASS 2: MASS VS V2 EXTRACTION ---
    TFile *fout = new TFile(outFile, "RECREATE");
    //TH2D *hMassVsV2 = new TH2D("hMassVsV2", "Mass vs v2;m_{inv};v_{2}/R", 80, 2.22, 2.37, 100, -1.5, 1.5);
    TH2D *hMassVsV2 = new TH2D("hMassVsV2", "Mass vs v_{2};m_{inv} (GeV/c^{2});v_{2}/R", 
			       80, 2.1, 2.5, N_VNBIN, vnbinning);
    for (Long64_t j = 0; j < tree->GetEntries(); j++) {
        tree->GetEntry(j);

        double QAx=0, QAy=0; int nA=0;
        double QBx=0, QBy=0; int nB=0;
        
        // Construct Q-vectors from HF
        for (int k = nSignalEmbed; k < n; k++) {
            if (etag[k] < -3.0) { QAx+=cos(2*phig[k]); QAy+=sin(2*phig[k]); nA++; }
            if (etag[k] > 3.0)  { QBx+=cos(2*phig[k]); QBy+=sin(2*phig[k]); nB++; }
        }

        // Correlate ALL particles (Signal + Background)
        for (int i = 0; i < n; i++) {
            // Only correlate particles in the central tracker region
            if (abs(etag[i]) > 1.0) continue; 

            double qx, qy; int count;
            // Eta-gap: correlate positive eta tracks with negative eta HF, and vice-versa
            if (etag[i] > 0) { qx = QAx; qy = QAy; count = nA; }
            else             { qx = QBx; qy = QBy; count = nB; }

            if (count > 0) {
                double u_dot_Q = (cos(2*phig[i])*(qx/count) + sin(2*phig[i])*(qy/count));
                hMassVsV2->Fill(massg[i], u_dot_Q / res_val);
            }
        }
    }
    hMassVsV2->Write();
    fout->Close();

    logFile << outFile << " | R_A = " << res_val << " | Events = " << tree->GetEntries() << endl;
    cout << ">>> DONE: " << outFile << " (Res: " << res_val << ")" << endl;
    delete tree;
}

int main(int argc, char** argv) {
    if (argc < 4) {
        cout << "Usage: ./analyze_toymodel <list.txt> <nOutputFiles> <prefix>" << endl;
        return 1;
    }
    string listFile = argv[1];
    int nOutputFiles = atoi(argv[2]);
    TString outPrefix = argv[3];

    vector<string> allFiles;
    ifstream infile(listFile);
    string line;
    while (getline(infile, line)) { if (!line.empty()) allFiles.push_back(line); }
    infile.close();

    ofstream logFile(string(outPrefix + "_summary.txt").c_str());
    logFile << "CMS Analysis Note HIN-25-022 Validation | nSignalEmbed=50" << endl;

    int filesPerJob = allFiles.size() / nOutputFiles;
    if (filesPerJob == 0) filesPerJob = 1;

    for (int i = 0; i < nOutputFiles; ++i) {
        int start = i * filesPerJob;
        int end = (i == nOutputFiles - 1) ? allFiles.size() : (i + 1) * filesPerJob;
        if (start >= allFiles.size()) break;
        analyze_SP_Job(allFiles, start, end, outPrefix + Form("_job%d.root", i), logFile);
    }
    logFile.close();
    return 0;
}
