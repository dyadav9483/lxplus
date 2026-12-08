#include <iostream>
#include <cstdlib>
#include <fstream>
#include <map>
#include <string>
#include <chrono>
#include <ctime>
#include <cstdlib>
#include <vector>

#include "TEfficiency.h"
#include "TChain.h"
#include "TFile.h"
#include "TTree.h"
#include "TString.h"
#include "TObjString.h"
#include "TSystem.h"
#include "TROOT.h"
#include "TFileCollection.h"
#include "TF1.h"  // Essential for loading the fit                                                         
#include "TH1.h"
#include "TH2.h"
#include "TH3.h"
#include "TMath.h"
#include "TComplex.h"
#include "TMVA/Tools.h"
#include "TMVA/Reader.h"

using namespace std;

// ==========================
// 1. ANALYSIS SETTINGS
// ==========================
const int N_CENTBIN = 1;
Double_t centbinning[N_CENTBIN+1] = {60, 100};

const int N_PTBIN_FINE = 12;
Double_t ptbinning_fine[N_PTBIN_FINE+1] = {4.0, 5.0, 6.0, 7.0, 8.0, 10.0, 12.5, 15.0, 17.5, 20.0, 25.0, 30.0, 40.0};

const int N_PTBIN_COARSE = 6;
Double_t ptbinning_coarse[N_PTBIN_COARSE+1] = {4.0, 6.0, 8.0, 10.0, 15.0, 25.0, 40.0};

Double_t GetBDTCut(Double_t pt, Int_t centrality) {
    Double_t bdtcut = -1.1;
    Double_t bdtcut_60_100[N_PTBIN_COARSE] = {0.115, 0.114, 0.033, 0.058, 0.001, -0.044};
    
    if (centrality < 60) return bdtcut;
    if (centrality >= 100) return bdtcut;

    for (int i = 0; i < N_PTBIN_COARSE; i++) {
        if (pt >= ptbinning_coarse[i]) {
            if (pt < ptbinning_coarse[i+1]) {
                bdtcut = bdtcut_60_100[i];
            }
        }
    }
    return bdtcut;
}

void getEfficiency_eff_acc_sep_weight(TString input_file, int itxtoutFile, TString out_file) {

    TFile *fWeights = TFile::Open("/afs/cern.ch/user/d/dyadav/LcAna_2023/Efficiency_new/DATA_MC_average/Weights_Final_XErrors.root");
    TF1 *f_weight = (TF1*)fWeights->Get("weight_fit");

    // --- HISTOGRAMS ---
    TH2D *h_binning = new TH2D("h_binning", "", N_CENTBIN, centbinning, N_PTBIN_COARSE, ptbinning_coarse);

    // Weighted Fine Histograms
    TH1D *h_acc_num_fine_w = new TH1D("h_acc_num_fine_w", "", N_PTBIN_FINE, ptbinning_fine);
    TH1D *h_acc_deno_fine_w = new TH1D("h_acc_deno_fine_w", "", N_PTBIN_FINE, ptbinning_fine);
    TH1D *h_eff_num_fine_w = new TH1D("h_eff_num_fine_w", "", N_PTBIN_FINE, ptbinning_fine);
    TH1D *h_eff_deno_fine_w = new TH1D("h_eff_deno_fine_w", "", N_PTBIN_FINE, ptbinning_fine);
    TH2D *h2_acc_num_fine_w = new TH2D("h2_acc_num_fine_w", "", N_CENTBIN, centbinning, N_PTBIN_FINE, ptbinning_fine);
    TH2D *h2_acc_deno_fine_w = new TH2D("h2_acc_deno_fine_w", "", N_CENTBIN, centbinning, N_PTBIN_FINE, ptbinning_fine);
    TH2D *h2_eff_num_fine_w = new TH2D("h2_eff_num_fine_w", "", N_CENTBIN, centbinning, N_PTBIN_FINE, ptbinning_fine);
    TH2D *h2_eff_deno_fine_w = new TH2D("h2_eff_deno_fine_w", "", N_CENTBIN, centbinning, N_PTBIN_FINE, ptbinning_fine);

    // Unweighted Fine Histograms
    TH1D *h_acc_num_fine_uw = new TH1D("h_acc_num_fine_uw", "", N_PTBIN_FINE, ptbinning_fine);
    TH1D *h_acc_deno_fine_uw = new TH1D("h_acc_deno_fine_uw", "", N_PTBIN_FINE, ptbinning_fine);
    TH1D *h_eff_num_fine_uw = new TH1D("h_eff_num_fine_uw", "", N_PTBIN_FINE, ptbinning_fine);
    TH1D *h_eff_deno_fine_uw = new TH1D("h_eff_deno_fine_uw", "", N_PTBIN_FINE, ptbinning_fine);
    TH2D *h2_acc_num_fine_uw = new TH2D("h2_acc_num_fine_uw", "", N_CENTBIN, centbinning, N_PTBIN_FINE, ptbinning_fine);
    TH2D *h2_acc_deno_fine_uw = new TH2D("h2_acc_deno_fine_uw", "", N_CENTBIN, centbinning, N_PTBIN_FINE, ptbinning_fine);
    TH2D *h2_eff_num_fine_uw = new TH2D("h2_eff_num_fine_uw", "", N_CENTBIN, centbinning, N_PTBIN_FINE, ptbinning_fine);
    TH2D *h2_eff_deno_fine_uw = new TH2D("h2_eff_deno_fine_uw", "", N_CENTBIN, centbinning, N_PTBIN_FINE, ptbinning_fine);

    TH1D* hists1D[] = {h_acc_num_fine_w, h_acc_deno_fine_w, h_eff_num_fine_w, h_eff_deno_fine_w, h_acc_num_fine_uw, h_acc_deno_fine_uw, h_eff_num_fine_uw, h_eff_deno_fine_uw};
    for(auto h : hists1D) h->Sumw2();
    TH2D* hists2D[] = {h2_acc_num_fine_w, h2_acc_deno_fine_w, h2_eff_num_fine_w, h2_eff_deno_fine_w, h2_acc_num_fine_uw, h2_acc_deno_fine_uw, h2_eff_num_fine_uw, h2_eff_deno_fine_uw};
    for(auto h : hists2D) h->Sumw2();

    // --- TMVA READER ---
    TMVA::Tools::Instance();
    TMVA::Reader *reader[N_PTBIN_COARSE];
    Float_t log10_dlengthsign_, dalpha_, dpt_, dchi2ndf_, dchi2cl_, dautrk1Pt_over_dpt_, dtheta_, dautrk_sumPt_over_dpt_, dautrk_pt_ratio_sum_;

    const char *path[N_PTBIN_COARSE] = {
        "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_files_2025/BDT_test/pt6to8/TMVAClassification_BDT.weights.xml",
        "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_files_2025/BDT_test/pt6to8/TMVAClassification_BDT.weights.xml",
        "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_files_2025/BDT_test/pt8to10/TMVAClassification_BDT.weights.xml",
        "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_files_2025/BDT_test/pt10to15/TMVAClassification_BDT.weights.xml",
        "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_files_2025/BDT_test/pt15to25/TMVAClassification_BDT.weights.xml",
        "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_files_2025/BDT_test/pt25to40/TMVAClassification_BDT.weights.xml"
    };

    for(int i=0; i<N_PTBIN_COARSE; i++){
        reader[i] = new TMVA::Reader("!Color:!Silent");
        reader[i]->AddVariable("TMath::Log10(dlengthsign)", &log10_dlengthsign_);
        reader[i]->AddVariable("dalpha", &dalpha_);
        if (i <= 3) {
            reader[i]->AddVariable("dpt", &dpt_);
            reader[i]->AddVariable("dchi2ndf", &dchi2ndf_);
            reader[i]->AddVariable("(dautrk1Pt)/dpt", &dautrk1Pt_over_dpt_);
            reader[i]->AddVariable("dtheta", &dtheta_);
        } else {
            reader[i]->AddVariable("dchi2cl", &dchi2cl_);
            reader[i]->AddVariable("dtheta", &dtheta_);
            reader[i]->AddVariable("(dautrk1Pt+dautrk2Pt+dautrk3Pt)/dpt", &dautrk_sumPt_over_dpt_);
            reader[i]->AddVariable("(dautrk1Pt/dautrk2Pt)+(dautrk2Pt/dautrk3Pt)+(dautrk3Pt/dautrk1Pt)", &dautrk_pt_ratio_sum_);
        }
        reader[i]->BookMVA(Form("BDT_%d", i), path[i]);
    }

    TChain *tree = new TChain("Dfinder/ntLambdaCtopkpi");
    TChain *tree_gen = new TChain("Dfinder/ntGen");
    ifstream fpr(input_file.Data()); string line;
    while(getline(fpr, line)) { tree->Add(line.c_str()); tree_gen->Add(line.c_str()); }
    tree->AddFriend(tree_gen);

    // --- BRANCHES ---
    const Int_t MAX=20000;
    Int_t Dsize, Gsize, centrality;
    Int_t Dgen[MAX], GisSignal[MAX], GpdgId[MAX], GBAncestorpdgId[MAX];
    Float_t Gpt[MAX], Gy[MAX], Dpt[MAX], Dy[MAX], Dalpha[MAX], DsvpvDistance[MAX], DsvpvDisErr[MAX], Dchi2cl[MAX], Dchi2ndf[MAX], Ddtheta[MAX];
    Float_t Dtrk1Pt[MAX], Dtrk2Pt[MAX], Dtrk3Pt[MAX], Dtrk1Eta[MAX], Dtrk2Eta[MAX], Dtrk3Eta[MAX];

    tree->SetBranchStatus("*", 0);
    for (const auto& p : { "Dsize", "Dgen","centrality", "Dpt", "Ddtheta", "Dy", "Dalpha", "DsvpvDistance", "DsvpvDisErr", "Dchi2cl", "Dchi2ndf", "Dtrk1Pt", "Dtrk2Pt", "Dtrk3Pt", "Dtrk1Eta", "Dtrk2Eta", "Dtrk3Eta","Gsize", "Gy" ,"Gpt", "GisSignal", "GpdgId"})
        tree->SetBranchStatus(p, 1);

    tree->SetBranchAddress("Dsize", &Dsize); tree->SetBranchAddress("Dgen", Dgen); tree->SetBranchAddress("centrality", &centrality);
    tree->SetBranchAddress("Dpt", Dpt); tree->SetBranchAddress("Ddtheta", Ddtheta); tree->SetBranchAddress("Dy", Dy);
    tree->SetBranchAddress("Dalpha", Dalpha); tree->SetBranchAddress("DsvpvDistance", DsvpvDistance); tree->SetBranchAddress("DsvpvDisErr", DsvpvDisErr);
    tree->SetBranchAddress("Dchi2cl", Dchi2cl); tree->SetBranchAddress("Dchi2ndf", Dchi2ndf);
    tree->SetBranchAddress("Dtrk1Pt", Dtrk1Pt); tree->SetBranchAddress("Dtrk2Pt", Dtrk2Pt); tree->SetBranchAddress("Dtrk3Pt", Dtrk3Pt);
    tree->SetBranchAddress("Dtrk1Eta", Dtrk1Eta); tree->SetBranchAddress("Dtrk2Eta", Dtrk2Eta); tree->SetBranchAddress("Dtrk3Eta", Dtrk3Eta);
    tree->SetBranchAddress("Gsize", &Gsize); tree->SetBranchAddress("Gy", Gy); tree->SetBranchAddress("Gpt", Gpt);
    tree->SetBranchAddress("GisSignal", GisSignal); tree->SetBranchAddress("GpdgId", GpdgId);

    Long64_t nentries = tree->GetEntries();

    // ================== 1. GEN LOOP ==================
    for (Long64_t i=0; i<nentries; i++) {
        tree->GetEntry(i);
        if (centrality < 60) continue;
        if (centrality >= 100) continue;

        for (int j=0; j<Gsize; j++) {
            if (abs(GpdgId[j]) != 4122) continue;
            if (GisSignal[j] < 15) continue;
            if (GisSignal[j] > 16) continue;

            double weight = f_weight->Eval(Gpt[j]);

            h_acc_deno_fine_w->Fill(Gpt[j], weight); h2_acc_deno_fine_w->Fill(centrality, Gpt[j], weight);
            h_acc_deno_fine_uw->Fill(Gpt[j], 1.0); h2_acc_deno_fine_uw->Fill(centrality, Gpt[j], 1.0);

            if (fabs(Gy[j]) >= 1.0) continue;
            if (Gpt[j] < 4.0) continue;
            if (Gpt[j] >= 40.0) continue;

            h_acc_num_fine_w->Fill(Gpt[j], weight); h_eff_deno_fine_w->Fill(Gpt[j], weight);
            h2_acc_num_fine_w->Fill(centrality, Gpt[j], weight); h2_eff_deno_fine_w->Fill(centrality, Gpt[j], weight);
            h_acc_num_fine_uw->Fill(Gpt[j], 1.0); h_eff_deno_fine_uw->Fill(Gpt[j], 1.0);
            h2_acc_num_fine_uw->Fill(centrality, Gpt[j], 1.0); h2_eff_deno_fine_uw->Fill(centrality, Gpt[j], 1.0);
        }
    }

    // ================== 2. RECO LOOP ==================
    for (Long64_t i=0; i<nentries; i++) {
        tree->GetEntry(i);
        if (i%10000==0) printf("RECOLOOP: %lld\n", i);
        
        if (centrality < 60) continue;
        if (centrality >= 100) continue;

        for (int j=0; j<Dsize; j++) {
            if (Dpt[j] < 4.0) continue;
            if (Dpt[j] >= 40.0) continue;

            Int_t i_pTbin = (h_binning->GetYaxis()->FindBin(Dpt[j])) - 1; 

            if (Dgen[j] != 23333) continue;
            if (fabs(Dy[j]) > 1.0) continue;
            if (fabs(Dtrk1Eta[j]) > 1.2) continue;
            if (fabs(Dtrk2Eta[j]) > 1.2) continue;
            if (fabs(Dtrk3Eta[j]) > 1.2) continue;
            if (DsvpvDisErr[j] == 0) continue;
            if (Dalpha[j] > 0.356) continue;
            
            log10_dlengthsign_ = TMath::Log10(DsvpvDistance[j] / DsvpvDisErr[j]);
            if (log10_dlengthsign_ < 0.429) continue;
            if (TMath::IsNaN(log10_dlengthsign_)) continue;

            // BDT Vars
            dalpha_ = Dalpha[j]; dpt_ = Dpt[j]; dtheta_ = Ddtheta[j];
            if (i_pTbin <= 3) {
                dchi2ndf_ = Dchi2ndf[j]; dautrk1Pt_over_dpt_ = Dtrk1Pt[j] / Dpt[j];
            } else {
                dchi2cl_ = Dchi2cl[j];
                dautrk_sumPt_over_dpt_ = (Dtrk1Pt[j] + Dtrk2Pt[j] + Dtrk3Pt[j]) / Dpt[j];
                dautrk_pt_ratio_sum_ = (Dtrk1Pt[j]/Dtrk2Pt[j]) + (Dtrk2Pt[j]/Dtrk3Pt[j]) + (Dtrk3Pt[j]/Dtrk1Pt[j]);
            }

            double mvaFi = reader[i_pTbin]->EvaluateMVA(Form("BDT_%d", i_pTbin));

            if (mvaFi > GetBDTCut(Dpt[j], centrality)) {
                double weight = f_weight->Eval(Dpt[j]);
                h_eff_num_fine_w->Fill(Dpt[j], weight); h2_eff_num_fine_w->Fill(centrality, Dpt[j], weight);
                h_eff_num_fine_uw->Fill(Dpt[j], 1.0); h2_eff_num_fine_uw->Fill(centrality, Dpt[j], 1.0);
            }
        }
    }

    TFile *fout = new TFile(Form("%s/AccEff_Fine_%d.root", out_file.Data(), itxtoutFile), "RECREATE");
    TDirectory *dirW = fout->mkdir("Weighted_Fine"); dirW->cd();
    for(auto h : {h_acc_num_fine_w, h_acc_deno_fine_w, h_eff_num_fine_w, h_eff_deno_fine_w}) h->Write();
    for(auto h : {h2_acc_num_fine_w, h2_acc_deno_fine_w, h2_eff_num_fine_w, h2_eff_deno_fine_w}) h->Write();
    
    TDirectory *dirUW = fout->mkdir("Unweighted_Fine"); dirUW->cd();
    for(auto h : {h_acc_num_fine_uw, h_acc_deno_fine_uw, h_eff_num_fine_uw, h_eff_deno_fine_uw}) h->Write();
    for(auto h : {h2_acc_num_fine_uw, h2_acc_deno_fine_uw, h2_eff_num_fine_uw, h2_eff_deno_fine_uw}) h->Write();
    fout->Close();
}

int main(int argc, char **argv) {
    if(argc == 4) getEfficiency_eff_acc_sep_weight(argv[1], atoi(argv[2]), argv[3]);
    return 0;
}
