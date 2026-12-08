#include <iostream>
#include <vector>
#include <fstream>
#include <complex>
#include <cmath>
#include "TChain.h"
#include "TFile.h"
#include "TH2D.h"
#include "TProfile.h"
#include "TMath.h"
#include "TString.h"

using namespace std;

void analyze_SP_Job_Qvector(const vector<string>& fileList, int startIdx, int endIdx, TString outFile, ofstream& logFile, int jobID) {
    TChain *tree = new TChain("tree");
    cout << "\n>>> [JOB " << jobID << "] INITIALIZING..." << endl;
    
    for (int i = startIdx; i < endIdx; ++i) {
        tree->Add(fileList[i].c_str());
    }

    Long64_t nEntries = tree->GetEntries();
    if (nEntries == 0) {
        cout << "!!! [JOB " << jobID << "] SKIPPING: No entries found." << endl;
        delete tree;
        return;
    }
    cout << "    Processing indices " << startIdx << " to " << endIdx << " (" << nEntries << " entries)" << endl;

    // 1. Variable Binning Definition
    const Int_t N_VNBIN = 65;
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

    const int nSignalEmbed = 50;

    // --- PASS 1: RESOLUTION (Symmetric R_A and R_B) ---
    cout << ">>> [JOB " << jobID << "] PASS 1: Calculating Resolution..." << endl;
    TProfile *pAB = new TProfile(Form("pAB_%d", jobID), "", 1, 0, 1);
    TProfile *pAC = new TProfile(Form("pAC_%d", jobID), "", 1, 0, 1);
    TProfile *pBC = new TProfile(Form("pBC_%d", jobID), "", 1, 0, 1);

    for (Long64_t j = 0; j < nEntries; j++) {
        tree->GetEntry(j);
        if (j % 100000 == 0) cout << "    Pass 1 Progress: " << (100.0*j/nEntries) << "%" << endl;

        std::complex<double> QA(0,0), QB(0,0), QC(0,0);
        int nA=0, nB=0, nC=0;

        for (int k = nSignalEmbed; k < n; k++) {
            std::complex<double> u_k = std::polar(1.0, 2.0 * (double)phig[k]);
            if (etag[k] < -3.0) { QA += u_k; nA++; }
            else if (etag[k] > 3.0)  { QB += u_k; nB++; }
            else if (abs(etag[k]) < 0.75) { QC += u_k; nC++; }
        }

        if (nA>0 && nB>0) pAB->Fill(0.5, (QA * std::conj(QB)).real() / (double(nA)*nB));
        if (nA>0 && nC>0) pAC->Fill(0.5, (QA * std::conj(QC)).real() / (double(nA)*nC));
        if (nB>0 && nC>0) pBC->Fill(0.5, (QB * std::conj(QC)).real() / (double(nB)*nC));
    }

    double RA_sq = pAB->GetBinContent(1) * pAC->GetBinContent(1) / pBC->GetBinContent(1);
    double RB_sq = pAB->GetBinContent(1) * pBC->GetBinContent(1) / pAC->GetBinContent(1);
    double RA = (RA_sq > 0) ? sqrt(RA_sq) : 0.0001;
    double RB = (RB_sq > 0) ? sqrt(RB_sq) : 0.0001;
    cout << ">>> [JOB " << jobID << "] RESOLUTION: R_A = " << RA << ", R_B = " << RB << endl;

    // --- PASS 2: CORRELATION ---
    cout << ">>> [JOB " << jobID << "] PASS 2: Correlating POIs..." << endl;
    TFile *fout = new TFile(outFile, "RECREATE");
    TH2D *hMassVsV2 = new TH2D("hMassVsV2", "Mass vs v_{2};m_{inv};v_{2}/R", 80, 2.1, 2.5, N_VNBIN, vnbinning);

    for (Long64_t j = 0; j < nEntries; j++) {
        tree->GetEntry(j);
        if (j % 100000 == 0) cout << "    Pass 2 Progress: " << (100.0*j/nEntries) << "%" << endl;

        std::complex<double> QA(0,0), QB(0,0);
        int nA=0, nB=0;

        for (int k = nSignalEmbed; k < n; k++) {
            if (etag[k] < -3.0) { QA += std::polar(1.0, 2.0 * (double)phig[k]); nA++; }
            if (etag[k] > 3.0)  { QB += std::polar(1.0, 2.0 * (double)phig[k]); nB++; }
        }

        for (int i = 0; i < n; i++) {
            if (abs(etag[i]) > 1.0) continue;
            
            std::complex<double> q_ref_avg;
            double res_to_use;
            if (etag[i] > 0) { q_ref_avg = QA / (double)nA; res_to_use = RA; }
            else             { q_ref_avg = QB / (double)nB; res_to_use = RB; }

            if (res_to_use > 0) {
                std::complex<double> u_i = std::polar(1.0, 2.0 * (double)phig[i]);
                double u_dot_Q = (u_i * std::conj(q_ref_avg)).real();
                hMassVsV2->Fill(massg[i], u_dot_Q / res_to_use);
            }
        }
    }
    hMassVsV2->Write();
    fout->Close();
    logFile << outFile << " | RA=" << RA << " | RB=" << RB << endl;
    cout << ">>> [JOB " << jobID << "] SUCCESS. File: " << outFile << endl;

    delete tree; delete pAB; delete pAC; delete pBC;
}

int main(int argc, char** argv) {
    if (argc < 4) { cout << "Usage: ./analyze <list> <nJobs> <prefix>" << endl; return 1; }
    vector<string> allFiles;
    ifstream infile(argv[1]); string line;
    while (getline(infile, line)) if (!line.empty()) allFiles.push_back(line);
    
    int nJobs = atoi(argv[2]);
    ofstream logFile(string(argv[3]) + "_summary.txt");
    int filesPerJob = allFiles.size() / nJobs;

    cout << "[INFO] Starting Batch Processing of " << allFiles.size() << " files into " << nJobs << " chunks." << endl;

    for (int i = 0; i < nJobs; ++i) {
        int start = i * filesPerJob;
        int end = (i == nJobs - 1) ? allFiles.size() : (i + 1) * filesPerJob;
        analyze_SP_Job_Qvector(allFiles, start, end, Form("%s_job%d.root", argv[3], i), logFile, i);
    }
    cout << "[DONE] All sequential jobs finished." << endl;
    return 0;
}
