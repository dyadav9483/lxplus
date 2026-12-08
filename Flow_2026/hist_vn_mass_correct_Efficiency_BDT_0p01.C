#include <set>
#include <cstdlib>
#include <iostream>
#include <fstream>
#include <map>
#include <string>
#include <chrono>
#include <ctime>
#include <vector>
#include "TChain.h"
#include "TFile.h"
#include "TTree.h"
#include "TString.h"
#include "TSystem.h"
#include "TROOT.h"
#include "TH1.h"
#include "TH2.h"
#include "TH3.h"
#include "TMath.h"
#include "TComplex.h"
#include "TMVA/Tools.h"
#include "TMVA/Reader.h"

using namespace std::chrono;
using namespace std;
using namespace TMVA;

// --- Analysis Constants ---
const int N_CENTBIN = 1;
Int_t min_centbin[N_CENTBIN] = {60};
Int_t max_centbin[N_CENTBIN] = {100};
TString label_centbin[N_CENTBIN] = {"cent30to50"};

const int N_PTBIN = 6;
Float_t min_pTbin[N_PTBIN] = {4.0, 6.0, 8.0, 10.0, 15.0, 25.0};
Float_t max_pTbin[N_PTBIN] = {6.0, 8.0, 10.0, 15.0, 25.0, 40.0};
TString label_pTbin[N_PTBIN] = {"pT4to6", "pT6to8", "pT8to10", "pT10to15", "pT15to25", "pT25to40"};

// Yield Calculation Binning
const int N_VNBIN = 6; 
Double_t vnbinning[N_VNBIN + 1] = {-9.0, -2.0, -1.0, 0.0, 1.0, 2.0, 9.0};

Double_t v2_den[N_CENTBIN];

// --- BDT Nominal Cuts ---
Double_t GetBDTCut(Double_t pt, Int_t CentBin) {
    Double_t bdtcut = -1.0;
    Double_t bdtcut_[N_PTBIN] = {0.115, 0.114, 0.033, 0.058, 0.001, -0.044};
    for (int i = 0; i < N_PTBIN; i++) {
        if (pt >= min_pTbin[i] && pt < max_pTbin[i]) bdtcut = bdtcut_[i];
    }
    return bdtcut;
}

Double_t GetBDTCutVar(Double_t pt, Int_t CentBin, Double_t shift) {
    Double_t val = GetBDTCut(pt, CentBin);
    return (val == -1.0) ? -1.0 : (val + shift);
}

void LoadResolution(TString resFile) {
    TFile *f = TFile::Open(resFile);
    if (!f || f->IsZombie()) { cout << "Error: Resolution file missing!" << endl; exit(1); }
    for (int i = 0; i < N_CENTBIN; i++) {
        TH1D *h1 = (TH1D*)f->Get(Form("Q2Q2_HFmHFp_Re_%s", label_centbin[i].Data()));
        TH1D *h2 = (TH1D*)f->Get(Form("Q2Q2_HFmTrk_Re_%s", label_centbin[i].Data()));
        TH1D *h3 = (TH1D*)f->Get(Form("Q2Q2_HFpTrk_Re_%s", label_centbin[i].Data()));
        v2_den[i] = TMath::Sqrt(TMath::Abs((h1->GetMean() * h2->GetMean()) / h3->GetMean()));
    }
    f->Close();
}

void hist_vn_mass_correct_Efficiency_BDT_0p01(TString input_list, int itxtoutFile, TString out_dir) {
    TH1::SetDefaultSumw2(kTRUE); 
    TH2::SetDefaultSumw2(kTRUE);
    
    gSystem->mkdir(out_dir, kTRUE);
    TString outfile_path = TString::Format("%s/MC_Yield_Flow_Results_%d.root", out_dir.Data(), itxtoutFile);

    TChain *tree = new TChain("Dfinder/ntLambdaCtopkpi");
    ifstream fpr(input_list.Data());
    string line;
    while (getline(fpr, line)) { if (!line.empty()) tree->Add(line.c_str()); }
    fpr.close();

    const int NUM_VARS = 15;
    TH2D *h_Ds_mass_v2[N_CENTBIN][N_PTBIN][NUM_VARS];
    TH1D *h_Lc_mass[N_CENTBIN][N_PTBIN][NUM_VARS];

    for (int c = 0; c < N_CENTBIN; c++) {
        for (int p = 0; p < N_PTBIN; p++) {
            for (int v = 0; v < NUM_VARS; v++) {
                h_Ds_mass_v2[c][p][v] = new TH2D(Form("h2_v2_c%d_p%d_v%d", c, p, v), ";m_{inv};v2_obs", 80, 2.1, 2.5, N_VNBIN, vnbinning);
                h_Lc_mass[c][p][v] = new TH1D(Form("h1_mass_c%d_p%d_v%d", c, p, v), ";m_{inv};Counts", 80, 2.1, 2.5);
                h_Ds_mass_v2[c][p][v]->SetDirectory(0);
                h_Lc_mass[c][p][v]->SetDirectory(0);
            }
        }
    }

    Int_t Dsize, centrality, Dgen[50000];
    Float_t ephfpAngle[3], ephfmAngle[3], ephfpQ[3], ephfmQ[3];
    Float_t Dpt[50000], Dphi[50000], Dmass[50000], Dy[50000], Dalpha[50000], DsvpvDistance[50000], DsvpvDisErr[50000], Dchi2ndf[50000], Dchi2cl[50000], Ddtheta[50000], Dtrk1Pt[50000], Dtrk2Pt[50000], Dtrk3Pt[50000], Dtrk1Eta[50000], Dtrk2Eta[50000], Dtrk3Eta[50000];

    tree->SetBranchAddress("Dsize", &Dsize);
    tree->SetBranchAddress("centrality", &centrality);
    tree->SetBranchAddress("ephfpAngle", ephfpAngle);
    tree->SetBranchAddress("ephfmAngle", ephfmAngle);
    tree->SetBranchAddress("ephfpQ", ephfpQ);
    tree->SetBranchAddress("ephfmQ", ephfmQ);
    tree->SetBranchAddress("Dpt", Dpt);
    tree->SetBranchAddress("Dphi", Dphi);
    tree->SetBranchAddress("Dmass", Dmass);
    tree->SetBranchAddress("Dy", Dy);
    tree->SetBranchAddress("Dalpha", Dalpha);
    tree->SetBranchAddress("DsvpvDistance", DsvpvDistance);
    tree->SetBranchAddress("DsvpvDisErr", DsvpvDisErr);
    tree->SetBranchAddress("Dchi2ndf", Dchi2ndf);
    tree->SetBranchAddress("Dchi2cl", Dchi2cl);
    tree->SetBranchAddress("Ddtheta", Ddtheta);
    tree->SetBranchAddress("Dtrk1Pt", Dtrk1Pt);
    tree->SetBranchAddress("Dtrk2Pt", Dtrk2Pt);
    tree->SetBranchAddress("Dtrk3Pt", Dtrk3Pt);
    tree->SetBranchAddress("Dtrk1Eta", Dtrk1Eta);
    tree->SetBranchAddress("Dtrk2Eta", Dtrk2Eta);
    tree->SetBranchAddress("Dtrk3Eta", Dtrk3Eta);
    tree->SetBranchAddress("Dgen", Dgen);

    // --- SYNCHRONIZED VARIABLE NAMES ---
    Float_t log10_dlengthsign_, dalpha_, f_dpt, dchi2ndf_val, dchi2cl_val, dautrk1Pt_over_dpt_, dtheta_val, dautrk_sumPt_over_dpt_, dautrk_pt_ratio_sum_;
    
    TMVA::Reader *reader[N_PTBIN];
    const char *xml_base = "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_files_2025/BDT_test/";
    const char *xml_bins[N_PTBIN] = {"pt6to8", "pt6to8", "pt8to10", "pt10to15", "pt15to25", "pt25to40"};

    for(int i=0; i<N_PTBIN; i++) {
        reader[i] = new TMVA::Reader("!Color:!Silent");
        TString xml_path = TString::Format("%s%s/TMVAClassification_BDT.weights.xml", xml_base, xml_bins[i]);
        if (i <= 3) {
            reader[i]->AddVariable("TMath::Log10(dlengthsign)", &log10_dlengthsign_);
            reader[i]->AddVariable("dalpha", &dalpha_);
            reader[i]->AddVariable("dpt", &f_dpt);
            reader[i]->AddVariable("dchi2ndf", &dchi2ndf_val);
            reader[i]->AddVariable("(dautrk1Pt)/dpt", &dautrk1Pt_over_dpt_);
            reader[i]->AddVariable("dtheta", &dtheta_val);
        } else {
            reader[i]->AddVariable("TMath::Log10(dlengthsign)", &log10_dlengthsign_);
            reader[i]->AddVariable("dalpha", &dalpha_);
            reader[i]->AddVariable("dchi2cl", &dchi2cl_val);
            reader[i]->AddVariable("dtheta", &dtheta_val);
            reader[i]->AddVariable("(dautrk1Pt+dautrk2Pt+dautrk3Pt)/dpt", &dautrk_sumPt_over_dpt_);
            reader[i]->AddVariable("(dautrk1Pt/dautrk2Pt)+(dautrk2Pt/dautrk3Pt)+(dautrk3Pt/dautrk1Pt)", &dautrk_pt_ratio_sum_);
        }
        reader[i]->BookMVA("BDT", xml_path);
    }

    Long64_t nentries = tree->GetEntries();
    for (Long64_t j = 0; j < nentries; j++) {
        tree->GetEntry(j);
        if (centrality < min_centbin[0] || centrality >= max_centbin[0]) continue;

        TComplex aux_Q2_HFm(ephfmQ[1]*TMath::Cos(2.0*ephfmAngle[1]), ephfmQ[1]*TMath::Sin(2.0*ephfmAngle[1]), 0);
        TComplex aux_Q2_HFp(ephfpQ[1]*TMath::Cos(2.0*ephfpAngle[1]), ephfpQ[1]*TMath::Sin(2.0*ephfpAngle[1]), 0);

        for (int i = 0; i < Dsize; i++) {
            if (Dgen[i] != 23333) continue; 
            if (DsvpvDisErr[i] == 0 || fabs(Dy[i]) > 1.0) continue;
            if (fabs(Dtrk1Eta[i]) > 1.2 || fabs(Dtrk2Eta[i]) > 1.2 || fabs(Dtrk3Eta[i]) > 1.2) continue;
            log10_dlengthsign_ = TMath::Log10(DsvpvDistance[i] / DsvpvDisErr[i]);
            if (TMath::IsNaN(log10_dlengthsign_) || log10_dlengthsign_ < 0.429 || Dalpha[i] > 0.356) continue;

            int p_idx = -1;
            for(int k=0; k<N_PTBIN; k++) if(Dpt[i]>=min_pTbin[k] && Dpt[i]<max_pTbin[k]) p_idx = k;
            if(p_idx == -1) continue;

            // --- SYNCHRONIZED ASSIGNMENT ---
            dalpha_ = Dalpha[i]; f_dpt = Dpt[i]; dtheta_val = Ddtheta[i];
            if (p_idx <= 3) {
                dchi2ndf_val = Dchi2ndf[i];
                dautrk1Pt_over_dpt_ = Dtrk1Pt[i] / Dpt[i];
            } else {
                dchi2cl_val = Dchi2cl[i];
                dautrk_sumPt_over_dpt_ = (Dtrk1Pt[i] + Dtrk2Pt[i] + Dtrk3Pt[i]) / Dpt[i];
                dautrk_pt_ratio_sum_ = (Dtrk1Pt[i]/Dtrk2Pt[i]) + (Dtrk2Pt[i]/Dtrk3Pt[i]) + (Dtrk3Pt[i]/Dtrk1Pt[i]);
            }

            double mva = reader[p_idx]->EvaluateMVA("BDT");

            TComplex aux_Q2_Ds(TMath::Cos(2.0 * Dphi[i]), TMath::Sin(2.0 * Dphi[i]), 0);
            Double_t aux_Q2Q2_DsHF_Re = (Dy[i] > 0) ? (aux_Q2_Ds * TComplex::Conjugate(aux_Q2_HFm)).Re() : (aux_Q2_Ds * TComplex::Conjugate(aux_Q2_HFp)).Re();
            Double_t v2_quantity = aux_Q2Q2_DsHF_Re / v2_den[0];

            auto fill = [&](int v, double cut) {
                if (mva > cut) {
                    h_Ds_mass_v2[0][p_idx][v]->Fill(Dmass[i], v2_quantity);
                    h_Lc_mass[0][p_idx][v]->Fill(Dmass[i]);
                }
            };

            fill(0, -1.0); 
            fill(1, GetBDTCut(Dpt[i], centrality)); 
            for(int s=1; s<=7; s++) fill(s+1, GetBDTCutVar(Dpt[i], centrality, -0.01*s));
            for(int s=1; s<=5; s++) fill(s+8, GetBDTCutVar(Dpt[i], centrality, 0.01*s));
            fill(14, -1.0); 
        }
    }

    TFile *fout = new TFile(outfile_path, "RECREATE");
    const char* dNames[NUM_VARS] = {"Raw_Signal", "Nominal_BDT", "Minus_0p01", "Minus_0p02", "Minus_0p03", "Minus_0p04", "Minus_0p05", "Minus_0p06", "Minus_0p07", "Plus_0p01", "Plus_0p02", "Plus_0p03", "Plus_0p04", "Plus_0p05", "Low_BDT_Cut"};
    for(int v=0; v<NUM_VARS; v++) {
        fout->mkdir(dNames[v])->cd();
        for(int p=0; p<N_PTBIN; p++) {
            h_Ds_mass_v2[0][p][v]->Write();
            h_Lc_mass[0][p][v]->Write();
        }
    }
    fout->Close();
}

int main(int argc, char *argv[]) {
    if (argc == 4) {
        LoadResolution("/afs/cern.ch/user/d/dyadav/LcAna_2023/Flow_2026/Combined_Resolution.root");
        hist_vn_mass_correct_Efficiency_BDT_0p01(TString(argv[1]), stoi(argv[2]), TString(argv[3]));
    } else {
        cout << "Usage: ./test.out list.txt <index> output_dir" << endl;
    }
    return 0;
}
