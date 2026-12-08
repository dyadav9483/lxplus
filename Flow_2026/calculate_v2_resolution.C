#include <set>
#include <cstdlib>
#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <chrono>
#include <ctime>
#include "TChain.h"
#include "TFile.h"
#include "TTree.h"
#include "TString.h"
#include "TH1.h"
#include "TMath.h"
#include "TComplex.h"
#include "TROOT.h"
#include "TSystem.h"

using namespace std::chrono;
using namespace std;

// --- Constants (Matching your flow analysis) ---
const int N_CENTBIN = 1;
Int_t min_centbin[N_CENTBIN] = {60};
Int_t max_centbin[N_CENTBIN] = {100};
TString label_centbin[N_CENTBIN] = {"cent30to50"};

void calculate_v2_resolution(TString input_file, int itxtoutFile, TString out_file) {

    TH1::SetDefaultSumw2();
    auto start = high_resolution_clock::now();

    // 1. Output Setup
    // Ensure the output directory exists (equivalent to mkdir -p)
    gSystem->mkdir(out_file, kTRUE); 
    TString outfile_path = TString::Format("%s/Resolution_file_%d.root", out_file.Data(), itxtoutFile);
    
    // 2. Histogram Initialization
    TH1D *hist_Q2Q2_HFmHFp_Re_centbin[N_CENTBIN];
    TH1D *hist_Q2Q2_HFmTrk_Re_centbin[N_CENTBIN];
    TH1D *hist_Q2Q2_HFpTrk_Re_centbin[N_CENTBIN];

    for (int i = 0; i < N_CENTBIN; i++) {
        hist_Q2Q2_HFmHFp_Re_centbin[i] = new TH1D(Form("Q2Q2_HFmHFp_Re_%s", label_centbin[i].Data()), "", 6000, -30000, 30000);
        hist_Q2Q2_HFmTrk_Re_centbin[i] = new TH1D(Form("Q2Q2_HFmTrk_Re_%s", label_centbin[i].Data()), "", 6000, -30000, 30000);
        hist_Q2Q2_HFpTrk_Re_centbin[i] = new TH1D(Form("Q2Q2_HFpTrk_Re_%s", label_centbin[i].Data()), "", 6000, -30000, 30000);
        
        hist_Q2Q2_HFmHFp_Re_centbin[i]->SetDirectory(0);
        hist_Q2Q2_HFmTrk_Re_centbin[i]->SetDirectory(0);
        hist_Q2Q2_HFpTrk_Re_centbin[i]->SetDirectory(0);
    }

    // 3. TChain Setup (Exactly as in hist_vn_mass.C)
    ifstream fpr(input_file.Data(), ios::in);
    if(!fpr.is_open()){
        cout << "Error: List of input files '" << input_file << "' not found!" << endl;
        return;
    }

    std::vector<TString> file_name_vector;
    string file_chain;
    while(getline(fpr, file_chain)) {
        if(file_chain.empty()) continue;
        file_name_vector.push_back(file_chain);
    }
    fpr.close();

    TChain *tree = new TChain("Dfinder/ntLambdaCtopkpi");
    for (std::vector<TString>::iterator listIterator = file_name_vector.begin(); listIterator != file_name_vector.end(); listIterator++) {
        cout << "Adding file:--- " << *listIterator << "--- to the chain" << endl;
        tree->Add(*listIterator);
    }

    // 4. Branch Setup
    Int_t centrality;
    Float_t ephfpAngle[3], ephfmAngle[3], ephfpQ[3], ephfmQ[3], eptkAngle[2], eptkQ[2];

    tree->SetBranchStatus("*", 0);
    tree->SetBranchStatus("centrality", 1);
    tree->SetBranchStatus("ephfpAngle", 1);
    tree->SetBranchStatus("ephfmAngle", 1);
    tree->SetBranchStatus("ephfpQ", 1);
    tree->SetBranchStatus("ephfmQ", 1);
    tree->SetBranchStatus("eptkAngle", 1);
    tree->SetBranchStatus("eptkQ", 1);

    tree->SetBranchAddress("centrality", &centrality);
    tree->SetBranchAddress("ephfpAngle", ephfpAngle);
    tree->SetBranchAddress("ephfmAngle", ephfmAngle);
    tree->SetBranchAddress("ephfpQ", ephfpQ);
    tree->SetBranchAddress("ephfmQ", ephfmQ);
    tree->SetBranchAddress("eptkAngle", eptkAngle);
    tree->SetBranchAddress("eptkQ", eptkQ);

    // 5. Event Loop
    Long64_t n_entries = tree->GetEntries();
    cout << "Total entries to process: " << n_entries << endl;

    for (Long64_t ii = 0; ii < n_entries; ii++) {
        tree->GetEntry(ii);
        if (ii % 100000 == 0) printf("Processing entry %lld / %lld \n", ii, n_entries);

        if (centrality < min_centbin[0] || centrality >= max_centbin[N_CENTBIN-1]) continue;

        // Harmonic n=2 Q-vectors
        TComplex aux_Q2_HFm(ephfmQ[1]*TMath::Cos(2.0*ephfmAngle[1]), ephfmQ[1]*TMath::Sin(2.0*ephfmAngle[1]), 0);
        TComplex aux_Q2_HFp(ephfpQ[1]*TMath::Cos(2.0*ephfpAngle[1]), ephfpQ[1]*TMath::Sin(2.0*ephfpAngle[1]), 0); 
        TComplex aux_Q2_Trk(eptkQ[0]*TMath::Cos(2.0*eptkAngle[0]), eptkQ[0]*TMath::Sin(2.0*eptkAngle[0]), 0);

        for (int i = 0; i < N_CENTBIN; i++) {
            if (centrality >= min_centbin[i] && centrality < max_centbin[i]) {
                hist_Q2Q2_HFmHFp_Re_centbin[i]->Fill((aux_Q2_HFm * TComplex::Conjugate(aux_Q2_HFp)).Re());
                hist_Q2Q2_HFmTrk_Re_centbin[i]->Fill((aux_Q2_HFm * TComplex::Conjugate(aux_Q2_Trk)).Re());
                hist_Q2Q2_HFpTrk_Re_centbin[i]->Fill((aux_Q2_HFp * TComplex::Conjugate(aux_Q2_Trk)).Re());
            }
        }
    }

    // 6. Final Calculation & Output Writing
    TFile *fout = new TFile(outfile_path, "RECREATE");
    if (!fout || fout->IsZombie()) {
        cout << "Error: Could not create output file " << outfile_path << endl;
        return;
    }
    fout->cd();

    for (int i = 0; i < N_CENTBIN; i++) {
        double mean_HFmHFp = hist_Q2Q2_HFmHFp_Re_centbin[i]->GetMean();
        double mean_HFmTrk  = hist_Q2Q2_HFmTrk_Re_centbin[i]->GetMean();
        double mean_HFpTrk  = hist_Q2Q2_HFpTrk_Re_centbin[i]->GetMean();

        double v2_res = 0;
        if (mean_HFpTrk != 0) {
            v2_res = TMath::Sqrt(TMath::Abs((mean_HFmHFp * mean_HFmTrk) / mean_HFpTrk));
        }

        cout << "Bin: " << label_centbin[i] << " | v2_resolution = " << v2_res << endl;

        hist_Q2Q2_HFmHFp_Re_centbin[i]->Write();
        hist_Q2Q2_HFmTrk_Re_centbin[i]->Write();
        hist_Q2Q2_HFpTrk_Re_centbin[i]->Write();
    }

    fout->Close();
    delete tree;

    auto stop = high_resolution_clock::now();
    auto duration = duration_cast<minutes>(stop - start);
    cout << "Completed in: " << duration.count() << " min. Output saved to: " << outfile_path << endl;
}

int main(int argc, char *argv[]) {
    if (argc == 4) {
        // argv[1]: input list, argv[2]: index, argv[3]: output directory
        calculate_v2_resolution(TString(argv[1]), std::stoi(argv[2]), TString(argv[3]));
    } else {
        cout << "Usage: ./test.out <input_list.txt> <index> <output_dir>" << endl;
        return 1;
    }
    return 0;
}
