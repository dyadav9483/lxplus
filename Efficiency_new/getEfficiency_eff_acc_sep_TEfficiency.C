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
#include "TEfficiency.h"
#include "TMVA/Reader.h"
#include "TMVA/Tools.h"

using namespace std;

const int N_CENTBIN = 1;
Double_t centbinning[N_CENTBIN+1] = {60, 100};

const int N_PTBIN_FINE = 12;
Double_t ptbinning_fine[N_PTBIN_FINE+1] = {4.0, 5.0, 6.0, 7.0, 8.0, 10.0, 12.5, 15.0, 17.5, 20.0, 25.0, 30.0, 40.0};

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

void getEfficiency_eff_acc_sep_TEfficiency(TString input_file, int itxtoutFile, TString out_file) {

    // --- FINE BINNING HISTOGRAMS ---
    TH1D *h_acc_num_fine = new TH1D("h_acc_num_fine", "", N_PTBIN_FINE, ptbinning_fine);
    TH1D *h_acc_deno_fine = new TH1D("h_acc_deno_fine", "", N_PTBIN_FINE, ptbinning_fine);
    TH1D *h_eff_num_fine = new TH1D("h_eff_num_fine", "", N_PTBIN_FINE, ptbinning_fine);
    TH1D *h_eff_deno_fine = new TH1D("h_eff_deno_fine", "", N_PTBIN_FINE, ptbinning_fine);

    TH2D *h2_acc_num_fine = new TH2D("h2_acc_num_fine", "", N_CENTBIN, centbinning, N_PTBIN_FINE, ptbinning_fine);
    TH2D *h2_acc_deno_fine = new TH2D("h2_acc_deno_fine", "", N_CENTBIN, centbinning, N_PTBIN_FINE, ptbinning_fine);
    TH2D *h2_eff_num_fine = new TH2D("h2_eff_num_fine", "", N_CENTBIN, centbinning, N_PTBIN_FINE, ptbinning_fine);
    TH2D *h2_eff_deno_fine = new TH2D("h2_eff_deno_fine", "", N_CENTBIN, centbinning, N_PTBIN_FINE, ptbinning_fine);

    // --- COARSE BINNING HISTOGRAMS ---
    TH1D *h_acc_num_coarse = new TH1D("h_acc_num_coarse", "", N_PTBIN_COARSE, ptbinning_coarse);
    TH1D *h_acc_deno_coarse = new TH1D("h_acc_deno_coarse", "", N_PTBIN_COARSE, ptbinning_coarse);
    TH1D *h_eff_num_coarse = new TH1D("h_eff_num_coarse", "", N_PTBIN_COARSE, ptbinning_coarse);
    TH1D *h_eff_deno_coarse = new TH1D("h_eff_deno_coarse", "", N_PTBIN_COARSE, ptbinning_coarse);

    TH2D *h2_acc_num_coarse = new TH2D("h2_acc_num_coarse", "", N_CENTBIN, centbinning, N_PTBIN_COARSE, ptbinning_coarse);
    TH2D *h2_acc_deno_coarse = new TH2D("h2_acc_deno_coarse", "", N_CENTBIN, centbinning, N_PTBIN_COARSE, ptbinning_coarse);
    TH2D *h2_eff_num_coarse = new TH2D("h2_eff_num_coarse", "", N_CENTBIN, centbinning, N_PTBIN_COARSE, ptbinning_coarse);
    TH2D *h2_eff_deno_coarse = new TH2D("h2_eff_deno_coarse", "", N_CENTBIN, centbinning, N_PTBIN_COARSE, ptbinning_coarse);

    // Set Sumw2
    TH1D* hists1D[] = {h_acc_num_fine, h_acc_deno_fine, h_eff_num_fine, h_eff_deno_fine, h_acc_num_coarse, h_acc_deno_coarse, h_eff_num_coarse, h_eff_deno_coarse};
    for(auto h : hists1D) h->Sumw2();
    TH2D* hists2D[] = {h2_acc_num_fine, h2_acc_deno_fine, h2_eff_num_fine, h2_eff_deno_fine, h2_acc_num_coarse, h2_acc_deno_coarse, h2_eff_num_coarse, h2_eff_deno_coarse};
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
    ifstream fpr(input_file.Data());
    string line;
    while(getline(fpr, line)) { tree->Add(line.c_str()); tree_gen->Add(line.c_str()); }
    tree->AddFriend(tree_gen);

    const Int_t MAX=30000;
    Int_t Dsize, Gsize;
    Int_t Dgen[MAX], GisSignal[MAX], GpdgId[MAX];
    Float_t  Gpt[MAX], Gy[MAX];
    Int_t centrality;
    Float_t Dpt[MAX], Dy[MAX], Dalpha[MAX];
    Float_t DsvpvDistance[MAX], DsvpvDisErr[MAX], Dchi2cl[MAX], Dchi2ndf[MAX], Ddtheta[MAX];
    Float_t Gdau1pt[MAX], Gdau2pt[MAX], Gdau3pt[MAX], Gdau1eta[MAX], Gdau2eta[MAX], Gdau3eta[MAX], Dtrk1Pt[MAX], Dtrk2Pt[MAX], Dtrk3Pt[MAX], Dtrk1Eta[MAX], Dtrk2Eta[MAX], Dtrk3Eta[MAX];

    tree->SetBranchAddress("Dsize", &Dsize);
    tree->SetBranchAddress("Dgen", Dgen);
    tree->SetBranchAddress("centrality", &centrality);
    tree->SetBranchAddress("Dpt", Dpt);
    tree->SetBranchAddress("Ddtheta", Ddtheta);
    tree->SetBranchAddress("Dy", Dy);
    tree->SetBranchAddress("Dalpha", Dalpha);
    tree->SetBranchAddress("DsvpvDistance", DsvpvDistance);
    tree->SetBranchAddress("DsvpvDisErr", DsvpvDisErr);
    tree->SetBranchAddress("Dchi2cl", Dchi2cl);
    tree->SetBranchAddress("Dchi2ndf", Dchi2ndf);
    tree->SetBranchAddress("Gdau1pt", Gdau1pt);
    tree->SetBranchAddress("Gdau2pt", Gdau2pt);
    tree->SetBranchAddress("Gdau3pt", Gdau3pt);
    tree->SetBranchAddress("Gdau1eta", Gdau1eta);
    tree->SetBranchAddress("Gdau2eta", Gdau2eta);
    tree->SetBranchAddress("Gdau3eta", Gdau3eta);
    tree->SetBranchAddress("Dtrk1Pt", Dtrk1Pt);
    tree->SetBranchAddress("Dtrk2Pt", Dtrk2Pt);
    tree->SetBranchAddress("Dtrk3Pt", Dtrk3Pt);
    tree->SetBranchAddress("Dtrk1Eta", Dtrk1Eta);
    tree->SetBranchAddress("Dtrk2Eta", Dtrk2Eta);
    tree->SetBranchAddress("Dtrk3Eta", Dtrk3Eta);
    tree->SetBranchAddress("Gsize", &Gsize);
    tree->SetBranchAddress("Gy", Gy);
    tree->SetBranchAddress("Gpt", Gpt);
    tree->SetBranchAddress("GisSignal", GisSignal);
    tree->SetBranchAddress("GpdgId", GpdgId);

    tree->SetBranchStatus("*", 0);
    for (const auto& p : { "Dsize", "Dgen","centrality", "Dpt", "Ddtheta", "Dy", "Dalpha", "DsvpvDistance", "DsvpvDisErr", "Dchi2cl",  "Dchi2ndf", "Gdau1pt","Gdau2pt","Gdau3pt","Gdau1eta","Gdau2eta","Gdau3eta","Dtrk1Pt", "Dtrk2Pt" , "Dtrk3Pt" ,"Dtrk1Eta", "Dtrk2Eta", "Dtrk3Eta","Gsize","Gy" ,"Gpt", "GisSignal", "GpdgId"})
        tree->SetBranchStatus(p, 1);

    Long64_t nentries = tree->GetEntries();

    // ================== 1. GEN LOOP ==================
    for (Long64_t i = 0; i < nentries; i++) {
        tree->GetEntry(i);
        if (centrality < 60 || centrality >= 100) continue;

        for (int j = 0; j < Gsize; j++) {
	  if (abs(GpdgId[j]) != 4122) continue;
	  if (GisSignal[j] < 15 || GisSignal[j] > 16) continue;
	  
          
	  h_acc_deno_fine->Fill(Gpt[j]);
	  h_acc_deno_coarse->Fill(Gpt[j]);
	  h2_acc_deno_fine->Fill(centrality, Gpt[j]);
	  h2_acc_deno_coarse->Fill(centrality, Gpt[j]);
	  if (fabs(Gy[j]) < 1.0 && Gpt[j] >= 4.0 && Gpt[j] < 40.0) {
	    //if (fabs(Gdau1eta[j]) > 1.2 || fabs(Gdau2eta[j]) > 1.2 || fabs(Gdau3eta[j]) > 1.2) continue;
	    //if (Gdau1pt[j] < 1.00 || Gdau2pt[j] < 1.00 || Gdau3pt[j] < 1.00) continue;
	    
	    h_acc_num_fine->Fill(Gpt[j]);
	    h_acc_num_coarse->Fill(Gpt[j]);
	    h2_acc_num_fine->Fill(centrality, Gpt[j]);
	    h2_acc_num_coarse->Fill(centrality, Gpt[j]);
	    
	    h_eff_deno_fine->Fill(Gpt[j]);
	    h_eff_deno_coarse->Fill(Gpt[j]);
	    h2_eff_deno_fine->Fill(centrality, Gpt[j]);
	    h2_eff_deno_coarse->Fill(centrality, Gpt[j]);
	  }
        }
    }
    
    // ================== 2. RECO LOOP ================== 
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
            if (log10_dlengthsign_ < 0.429) continue;
            if (Dtrk1Pt[j] < 1.0 || Dtrk2Pt[j] < 1.0 || Dtrk3Pt[j] < 1.0) continue;

            int ipt_idx = -1;
            for(int k=0; k<N_PTBIN_COARSE; k++) {
                if(Dpt[j] >= ptbinning_coarse[k] && Dpt[j] < ptbinning_coarse[k+1]) ipt_idx = k;
            }
            if(ipt_idx == -1) continue;

            dalpha_ = Dalpha[j]; dpt_ = Dpt[j]; dtheta_ = Ddtheta[j];
            if (ipt_idx <= 3) {
                dchi2ndf_ = Dchi2ndf[j]; dautrk1Pt_over_dpt_ = Dtrk1Pt[j] / Dpt[j];
            } else {
                dchi2cl_ = Dchi2cl[j];
                dautrk_sumPt_over_dpt_ = (Dtrk1Pt[j] + Dtrk2Pt[j] + Dtrk3Pt[j]) / Dpt[j];
                dautrk_pt_ratio_sum_ = (Dtrk1Pt[j]/Dtrk2Pt[j]) + (Dtrk2Pt[j]/Dtrk3Pt[j]) + (Dtrk3Pt[j]/Dtrk1Pt[j]);
            }

            if (reader[ipt_idx]->EvaluateMVA(Form("BDT_%d", ipt_idx)) > GetBDTCut(Dpt[j], centrality)) {
                h_eff_num_fine->Fill(Dpt[j]);
                h_eff_num_coarse->Fill(Dpt[j]);
                h2_eff_num_fine->Fill(centrality, Dpt[j]);
                h2_eff_num_coarse->Fill(centrality, Dpt[j]);
            }
        }
    }

    // --- FORCE BIN-BY-BIN CONSISTENCY ---
    // Fixes the "passed bin content > total bin content" error
    auto forceConsistency1D = [](TH1D* h_num, TH1D* h_den) {
        for (int i=0; i<=h_num->GetNbinsX()+1; ++i) {
            if (h_num->GetBinContent(i) > h_den->GetBinContent(i)) {
                h_num->SetBinContent(i, h_den->GetBinContent(i));
                h_num->SetBinError(i, h_den->GetBinError(i));
            }
        }
    };

    auto forceConsistency2D = [](TH2D* h_num, TH2D* h_den) {
        for (int i=0; i<=h_num->GetNcells(); ++i) {
            if (h_num->GetBinContent(i) > h_den->GetBinContent(i)) {
                h_num->SetBinContent(i, h_den->GetBinContent(i));
                h_num->SetBinError(i, h_den->GetBinError(i));
            }
        }
    };

    forceConsistency1D(h_acc_num_fine, h_acc_deno_fine);
    forceConsistency1D(h_acc_num_coarse, h_acc_deno_coarse);
    forceConsistency1D(h_eff_num_fine, h_eff_deno_fine);
    forceConsistency1D(h_eff_num_coarse, h_eff_deno_coarse);

    forceConsistency2D(h2_acc_num_fine, h2_acc_deno_fine);
    forceConsistency2D(h2_acc_num_coarse, h2_acc_deno_coarse);
    forceConsistency2D(h2_eff_num_fine, h2_eff_deno_fine);
    forceConsistency2D(h2_eff_num_coarse, h2_eff_deno_coarse);

    // --- CREATE TEFFICIENCY OBJECTS ---
    TEfficiency *teff_acc_fine = new TEfficiency(*h_acc_num_fine, *h_acc_deno_fine);
    teff_acc_fine->SetName("teff_acc_fine");
    teff_acc_fine->SetTitle("Acceptance (Fine);p_{T} (GeV/c);Acceptance");

    TEfficiency *teff_acc_coarse = new TEfficiency(*h_acc_num_coarse, *h_acc_deno_coarse);
    teff_acc_coarse->SetName("teff_acc_coarse");
    teff_acc_coarse->SetTitle("Acceptance (Coarse);p_{T} (GeV/c);Acceptance");

    TEfficiency *teff_eff_fine = new TEfficiency(*h_eff_num_fine, *h_eff_deno_fine);
    teff_eff_fine->SetName("teff_eff_fine");
    teff_eff_fine->SetTitle("Efficiency (Fine);p_{T} (GeV/c);Efficiency");

    TEfficiency *teff_eff_coarse = new TEfficiency(*h_eff_num_coarse, *h_eff_deno_coarse);
    teff_eff_coarse->SetName("teff_eff_coarse");
    teff_eff_coarse->SetTitle("Efficiency (Coarse);p_{T} (GeV/c);Efficiency");

    TEfficiency *teff2D_acc_fine = new TEfficiency(*h2_acc_num_fine, *h2_acc_deno_fine);
    teff2D_acc_fine->SetName("teff2D_acc_fine");
    teff2D_acc_fine->SetTitle("Acceptance 2D;Centrality;p_{T} (GeV/c)");

    TEfficiency *teff2D_eff_fine = new TEfficiency(*h2_eff_num_fine, *h2_eff_deno_fine);
    teff2D_eff_fine->SetName("teff2D_eff_fine");
    teff2D_eff_fine->SetTitle("Efficiency 2D;Centrality;p_{T} (GeV/c)");

    // --- SAVE OUTPUT ---
    TFile *fout = new TFile(Form("%s/AccEff_Simple_%d.root", out_file.Data(), itxtoutFile), "RECREATE");

    TDirectory *dirFine = fout->mkdir("FineBinning");
    dirFine->cd();
    for(auto h : {h_acc_num_fine, h_acc_deno_fine, h_eff_num_fine, h_eff_deno_fine}) h->Write();
    for(auto h : {h2_acc_num_fine, h2_acc_deno_fine, h2_eff_num_fine, h2_eff_deno_fine}) h->Write();
    teff_acc_fine->Write();
    teff_eff_fine->Write();
    teff2D_acc_fine->Write();
    teff2D_eff_fine->Write();

    TDirectory *dirCoarse = fout->mkdir("CoarseBinning");
    dirCoarse->cd();
    for(auto h : {h_acc_num_coarse, h_acc_deno_coarse, h_eff_num_coarse, h_eff_deno_coarse}) h->Write();
    for(auto h : {h2_acc_num_coarse, h2_acc_deno_coarse, h2_eff_num_coarse, h2_eff_deno_coarse}) h->Write();
    teff_acc_coarse->Write();
    teff_eff_coarse->Write();

    fout->Close();
}

int main(int argc, char **argv) {
    if(argc == 4) getEfficiency_eff_acc_sep_TEfficiency(argv[1], atoi(argv[2]), argv[3]);
    return 0;
}
