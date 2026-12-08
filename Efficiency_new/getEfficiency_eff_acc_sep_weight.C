#include <iostream>
#include <cstdlib>
#include <fstream>
#include <string>
#include <vector>

#include "TChain.h"
#include "TFile.h"
#include "TTree.h"
#include "TString.h"
#include "TH1.h"
#include "TH2.h"
#include "TMath.h"
#include "TF1.h"
#include "TMVA/Reader.h"
#include "TMVA/Tools.h"

using namespace std;

// ==========================
// 1. ANALYSIS SETTINGS
// ==========================
const int N_CENTBIN = 1;
Double_t centbinning[N_CENTBIN+1] = {60, 100};
/*
const int N_PTBIN_FINE = 12;
Double_t ptbinning_fine[N_PTBIN_FINE+1] = {4.0, 5.0, 6.0, 7.0, 8.0, 10.0, 12.5, 15.0, 17.5, 20.0, 25.0, 30.0, 40.0};
*/
/*
const int N_PTBIN_FINE = 22; // Reduced from 24 to 21 to accommodate wider bins
Double_t ptbinning_fine[N_PTBIN_FINE + 1] = {
  // Width 0.4: 4.0 to 7.2 (8 bins)
  4.0, 4.4, 4.8, 5.2, 5.6, 6.0, 6.4, 6.8, 7.2, 
  // Width 0.8: 7.2 to 12.0 (6 bins)
  8.0, 8.8, 9.6, 10.4, 11.2, 12.0, 
  // Width 1.6: 12.0 to 20.0 (5 bins)
  13.6, 15.2, 16.8, 18.4, 20.0, 
  // Large Bins: 20.0 to 40.0 (3 bins)
  25.0, 32.0, 40.0 
};
*/

const int N_PTBIN_FINE = 12; // Reduced from 24 to 21 to accommodate wider bins
Double_t ptbinning_fine[N_PTBIN_FINE + 1] = {
  // Width 0.4: 4.0 to 7.2 (8 bins)
  4.0, 5.0, 6.0, 7.0, 
  // Width 0.8: 7.2 to 12.0 (6 bins)
  8.0, 10.0, 12.0, 
  // Width 1.6: 12.0 to 20.0 (5 bins)
  14.0 , 16.0, 20.0, 
  // Large Bins: 20.0 to 40.0 (3 bins)
  25.0, 32.0, 40.0 

};
const int N_PTBIN_COARSE = 6;
Double_t ptbinning_coarse[N_PTBIN_COARSE+1] = {4.0, 6.0, 8.0, 10.0, 15.0, 25.0, 40.0};

Double_t GetBDTCut(Double_t pt, Int_t centrality) {
    Double_t bdtcut = -1.1;
    Double_t bdtcut_60_100[N_PTBIN_COARSE] = {0.115, 0.114, 0.033, 0.058, 0.001, -0.044};
    if (centrality >= 60 && centrality < 100) {
        for (int i = 0; i < N_PTBIN_COARSE; i++) {
            if (pt >= ptbinning_coarse[i] && pt < ptbinning_coarse[i+1]) bdtcut = bdtcut_60_100[i];
        }
    }
    return bdtcut;
}

void getEfficiency_eff_acc_sep_weight(TString input_file, int itxtoutFile, TString out_file) {

    // Load Weight Function
    TFile *fWeights = TFile::Open("/afs/cern.ch/user/d/dyadav/LcAna_2023/Efficiency_new/DATA_MC_average/Weights_Final_XErrors.root");
    if (!fWeights || fWeights->IsZombie()) return;
    TF1 *f_weight = (TF1*)fWeights->Get("weight_fit");

    // --- 1. HISTOGRAMS ---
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

    for(auto h : {h_acc_num_fine_w, h_acc_deno_fine_w, h_eff_num_fine_w, h_eff_deno_fine_w, h_acc_num_fine_uw, h_acc_deno_fine_uw, h_eff_num_fine_uw, h_eff_deno_fine_uw}) h->Sumw2();
    for(auto h : {h2_acc_num_fine_w, h2_acc_deno_fine_w, h2_eff_num_fine_w, h2_eff_deno_fine_w, h2_acc_num_fine_uw, h2_acc_deno_fine_uw, h2_eff_num_fine_uw, h2_eff_deno_fine_uw}) h->Sumw2();

    // --- 2. TMVA READER ---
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

    const Int_t MAX=30000;
    Int_t Dsize, Gsize, centrality;
    Int_t Dgen[MAX], GisSignal[MAX], GpdgId[MAX], GBAncestorpdgId[MAX];
    Float_t Gpt[MAX], Gy[MAX], Dpt[MAX], Dy[MAX], Dalpha[MAX], DsvpvDistance[MAX], DsvpvDisErr[MAX], Dchi2cl[MAX], Dchi2ndf[MAX], Ddtheta[MAX];
    Float_t Gdau1pt[MAX], Gdau2pt[MAX], Gdau3pt[MAX], Gdau1eta[MAX], Gdau2eta[MAX], Gdau3eta[MAX];
    Float_t Gtk1pt[MAX], Gtk2pt[MAX], Gtk3pt[MAX], Gtk1eta[MAX], Gtk2eta[MAX], Gtk3eta[MAX];
    Float_t Dtrk1Pt[MAX], Dtrk2Pt[MAX], Dtrk3Pt[MAX], Dtrk1Eta[MAX], Dtrk2Eta[MAX], Dtrk3Eta[MAX];

    // --- 3. SET BRANCH ADDRESSES ---
    tree->SetBranchAddress("Dsize", &Dsize); tree->SetBranchAddress("Dgen", Dgen); tree->SetBranchAddress("centrality", &centrality);
    tree->SetBranchAddress("Dpt", Dpt); tree->SetBranchAddress("Ddtheta", &Ddtheta); tree->SetBranchAddress("Dy", Dy);
    tree->SetBranchAddress("Dalpha", Dalpha); tree->SetBranchAddress("DsvpvDistance", DsvpvDistance); tree->SetBranchAddress("DsvpvDisErr", DsvpvDisErr);
    tree->SetBranchAddress("Dchi2cl", Dchi2cl); tree->SetBranchAddress("Dchi2ndf", Dchi2ndf);
    tree->SetBranchAddress("Gdau1pt", Gdau1pt); tree->SetBranchAddress("Gdau2pt", Gdau2pt); tree->SetBranchAddress("Gdau3pt", Gdau3pt);
    tree->SetBranchAddress("Gdau1eta", Gdau1eta); tree->SetBranchAddress("Gdau2eta", Gdau2eta); tree->SetBranchAddress("Gdau3eta", Gdau3eta);
    tree->SetBranchAddress("Gtk1pt", Gtk1pt); tree->SetBranchAddress("Gtk2pt", Gtk2pt); tree->SetBranchAddress("Gtk3pt", Gtk3pt);
    tree->SetBranchAddress("Gtk1eta", Gtk1eta); tree->SetBranchAddress("Gtk2eta", Gtk2eta); tree->SetBranchAddress("Gtk3eta", Gtk3eta);
    tree->SetBranchAddress("Dtrk1Pt", Dtrk1Pt); tree->SetBranchAddress("Dtrk2Pt", Dtrk2Pt); tree->SetBranchAddress("Dtrk3Pt", Dtrk3Pt);
    tree->SetBranchAddress("Dtrk1Eta", Dtrk1Eta); tree->SetBranchAddress("Dtrk2Eta", Dtrk2Eta); tree->SetBranchAddress("Dtrk3Eta", Dtrk3Eta);
    tree->SetBranchAddress("Gsize", &Gsize); tree->SetBranchAddress("Gy", Gy); tree->SetBranchAddress("Gpt", Gpt);
    tree->SetBranchAddress("GisSignal", GisSignal); tree->SetBranchAddress("GpdgId", GpdgId);
    tree->SetBranchAddress("GBAncestorpdgId", &GBAncestorpdgId);

    tree->SetBranchStatus("*", 0);
    for (const auto& p : { "Dsize", "Dgen","centrality", "Dpt", "Ddtheta", "Dy", "Dalpha", "DsvpvDistance", "DsvpvDisErr", "Dchi2cl",  "Dchi2ndf", "Gdau1pt","Gdau2pt","Gdau3pt","Gdau1eta","Gdau2eta","Gdau3eta","Gtk1pt","Gtk2pt","Gtk3pt","Gtk1eta","Gtk2eta","Gtk3eta","Dtrk1Pt", "Dtrk2Pt" , "Dtrk3Pt" ,"Dtrk1Eta", "Dtrk2Eta", "Dtrk3Eta","Gsize", "Gy" ,"Gpt", "GisSignal", "GpdgId", "GBAncestorpdgId"})
        tree->SetBranchStatus(p, 1);

    Long64_t nentries = tree->GetEntries();

    // ================== 4. GEN LOOP ==================
    for (Long64_t i = 0; i < nentries; i++) {
        tree->GetEntry(i);
        if (centrality < 60 || centrality >= 100) continue;

        for (int j = 0; j < Gsize; j++) {
            if (abs(GpdgId[j]) != 4122 || GisSignal[j] < 15 || GisSignal[j] > 16) continue;

            if (fabs(Gy[j]) < 1.0 && Gpt[j] >= 4.0 && Gpt[j] < 40.0) {
                double weight = f_weight->Eval(Gpt[j]);
		//cout<<"pt = "<<Gpt[j]<<" , gen weight = "<<weight<<endl;
                h_acc_deno_fine_w->Fill(Gpt[j], weight); h2_acc_deno_fine_w->Fill(centrality, Gpt[j], weight);
                h_acc_deno_fine_uw->Fill(Gpt[j], 1.0); h2_acc_deno_fine_uw->Fill(centrality, Gpt[j], 1.0);

                if (fabs(Gdau1eta[j]) > 1.2 || fabs(Gdau2eta[j]) > 1.2 || fabs(Gdau3eta[j]) > 1.2) continue;
                if (Gdau1pt[j] < 1.00 || Gdau2pt[j] < 1.00 || Gdau3pt[j] < 1.00) continue;

                h_acc_num_fine_w->Fill(Gpt[j], weight); h_eff_deno_fine_w->Fill(Gpt[j], weight);
                h2_acc_num_fine_w->Fill(centrality, Gpt[j], weight); h2_eff_deno_fine_w->Fill(centrality, Gpt[j], weight);

                h_acc_num_fine_uw->Fill(Gpt[j], 1.0); h_eff_deno_fine_uw->Fill(Gpt[j], 1.0);
                h2_acc_num_fine_uw->Fill(centrality, Gpt[j], 1.0); h2_eff_deno_fine_uw->Fill(centrality, Gpt[j], 1.0);
            }
        }
    }

    // ================== 5. RECO LOOP ==================
    for (Long64_t i=0; i<nentries; i++) {
        tree->GetEntry(i);
        if (centrality < 60 || centrality >= 100) continue;

        for (int j=0; j<Dsize; j++) {
            if (Dgen[j] != 23333 ) continue;
            if (Dpt[j] < 4.0 || Dpt[j] >= 40.0) continue;
            if (fabs(Dy[j]) > 1.0) continue;
            if (fabs(Dtrk1Eta[j]) > 1.2 || fabs(Dtrk2Eta[j]) > 1.2 || fabs(Dtrk3Eta[j]) > 1.2) continue;
            if (DsvpvDisErr[j] <= 0 || Dalpha[j] > 0.356) continue;

            log10_dlengthsign_ = TMath::Log10(DsvpvDistance[j] / DsvpvDisErr[j]);
            if (log10_dlengthsign_ < 0.429 || TMath::IsNaN(log10_dlengthsign_)) continue;
            if (Dtrk1Pt[j] < 1.0 || Dtrk2Pt[j] < 1.0 || Dtrk3Pt[j] < 1.0) continue;

            // Binning logic
            Int_t i_pTbin = (h_binning->GetYaxis()->FindBin(Dpt[j])) - 1;
            if (i_pTbin < 0 || i_pTbin >= N_PTBIN_COARSE) continue;

            dalpha_ = Dalpha[j]; dpt_ = Dpt[j]; dtheta_ = Ddtheta[j];
            if (i_pTbin <= 3) {
                dchi2ndf_ = Dchi2ndf[j]; dautrk1Pt_over_dpt_ = Dtrk1Pt[j] / Dpt[j];
            } else {
                dchi2cl_ = Dchi2cl[j];
                dautrk_sumPt_over_dpt_ = (Dtrk1Pt[j] + Dtrk2Pt[j] + Dtrk3Pt[j]) / Dpt[j];
                dautrk_pt_ratio_sum_ = (Dtrk1Pt[j]/Dtrk2Pt[j]) + (Dtrk2Pt[j]/Dtrk3Pt[j]) + (Dtrk3Pt[j]/Dtrk1Pt[j]);
            }

            if (reader[i_pTbin]->EvaluateMVA(Form("BDT_%d", i_pTbin)) > GetBDTCut(Dpt[j], centrality)) {
                double weight = f_weight->Eval(Dpt[j]);

		//cout<<"pt = "<<Dpt[j]<<" ,reco weight = "<<weight<<endl;
		h_eff_num_fine_w->Fill(Dpt[j], weight); h2_eff_num_fine_w->Fill(centrality, Dpt[j], weight);
                h_eff_num_fine_uw->Fill(Dpt[j], 1.0); h2_eff_num_fine_uw->Fill(centrality, Dpt[j], 1.0);
            }
        }
    }

    TFile *fout = new TFile(Form("%s/AccEff_Weighted_%d.root", out_file.Data(), itxtoutFile), "RECREATE");
    
    // Weighted directory
    TDirectory *dirW = fout->mkdir("Weighted_Fine"); dirW->cd();
    h_acc_num_fine_w->SetName("h_acc_num_fine"); h_acc_num_fine_w->Write();
    h_acc_deno_fine_w->SetName("h_acc_deno_fine"); h_acc_deno_fine_w->Write();
    h_eff_num_fine_w->SetName("h_eff_num_fine"); h_eff_num_fine_w->Write();
    h_eff_deno_fine_w->SetName("h_eff_deno_fine"); h_eff_deno_fine_w->Write();
    h2_acc_num_fine_w->SetName("h2_acc_num_fine"); h2_acc_num_fine_w->Write();
    h2_acc_deno_fine_w->SetName("h2_acc_deno_fine"); h2_acc_deno_fine_w->Write();
    h2_eff_num_fine_w->SetName("h2_eff_num_fine"); h2_eff_num_fine_w->Write();
    h2_eff_deno_fine_w->SetName("h2_eff_deno_fine"); h2_eff_deno_fine_w->Write();

    // Unweighted directory
    TDirectory *dirUW = fout->mkdir("Unweighted_Fine"); dirUW->cd();
    h_acc_num_fine_uw->SetName("h_acc_num_fine"); h_acc_num_fine_uw->Write();
    h_acc_deno_fine_uw->SetName("h_acc_deno_fine"); h_acc_deno_fine_uw->Write();
    h_eff_num_fine_uw->SetName("h_eff_num_fine"); h_eff_num_fine_uw->Write();
    h_eff_deno_fine_uw->SetName("h_eff_deno_fine"); h_eff_deno_fine_uw->Write();
    h2_acc_num_fine_uw->SetName("h2_acc_num_fine"); h2_acc_num_fine_uw->Write();
    h2_acc_deno_fine_uw->SetName("h2_acc_deno_fine"); h2_acc_deno_fine_uw->Write();
    h2_eff_num_fine_uw->SetName("h2_eff_num_fine"); h2_eff_num_fine_uw->Write();
    h2_eff_deno_fine_uw->SetName("h2_eff_deno_fine"); h2_eff_deno_fine_uw->Write();

    fout->Close();
}

int main(int argc, char **argv) {
    if(argc == 4) getEfficiency_eff_acc_sep_weight(argv[1], atoi(argv[2]), argv[3]);
    return 0;
}
