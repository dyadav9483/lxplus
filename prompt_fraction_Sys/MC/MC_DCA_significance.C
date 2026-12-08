#include <cstdlib>
#include <iostream>
#include <fstream>
#include <map>
#include <string>
#include <chrono>
#include <ctime>
#include <cstdlib>
#include <vector>

#include "TChain.h"
#include "TFile.h"
#include "TTree.h"
#include "TString.h"
#include "TObjString.h"
#include "TSystem.h"
#include "TROOT.h"
#include "TFileCollection.h"
#include "TH1.h"
#include "TMath.h"
#include "TComplex.h"
#include "TH2.h"
#include "TH3.h"

#include "TMVA/Tools.h"
#include "TMVA/Reader.h"

using namespace TMVA;
using namespace std;
using namespace std::chrono;

// =========================================================================
// 1. GLOBAL CONFIGURATION
// =========================================================================

// --- Centrality Config ---
const int N_CENTBIN = 1;
Int_t min_centbin[N_CENTBIN] = {60};
Int_t max_centbin[N_CENTBIN] = {100};
Double_t centbinning[N_CENTBIN+1] = {60, 100};
const char* label_centbin[N_CENTBIN] = {"cent30to50"};

// --- Output Histogram Binning (5 bins, last is 15-40) ---
const int N_PTBIN_OUTPUT = 5;
Float_t min_pTbin[N_PTBIN_OUTPUT] = {4.0, 6.0, 8.0, 10.0, 15.0};
Float_t max_pTbin[N_PTBIN_OUTPUT] = {6.0, 8.0, 10.0, 15.0, 40.0};
Double_t ptbinning[N_PTBIN_OUTPUT+1] = {4.0, 6.0, 8.0, 10.0, 15.0, 40.0};
const char* label_pTbin[N_PTBIN_OUTPUT] = {"pT4to6", "pT6to8", "pT8to10", "pT10to15", "pT15to40"};
TString pTbin[N_PTBIN_OUTPUT] = {"4.0 < pT < 6.0", "6.0 < pT < 8.0", "8.0 < pT < 10.0 GeV", "10.0 < pT < 15.0 GeV", "15.0 < pT < 40.0"};

// --- DCA Significance Binning (UPDATED for Significance) ---
const Int_t bins_dca = 7; // Changed from 6 to 7 to match significance bins
Double_t DCA[bins_dca+1] = {0.35, 0.88, 1.15, 1.59, 2.12, 3.10, 4.96, 18.05};

// Labels for these bins (optional usage)
const char* label_dca[bins_dca] = {
    "dcaSig_0p35to0p88",
    "dcaSig_0p88to1p15",
    "dcaSig_1p15to1p59",
    "dcaSig_1p59to2p12",
    "dcaSig_2p12to3p10",
    "dcaSig_3p10to4p96",
    "dcaSig_4p96to18p05"
};

// --- Scale Factors ---
const Int_t numScaleFactor = 80;
Double_t ScaleFactor[numScaleFactor+1]; // Populated in main function
const char* xconst[numScaleFactor+1] = {"x0p4","x0p42","x0p44","x0p46","x0p48","x0p5","x0p52","x0p54","x0p56","x0p58","x0p6","x0p62","x0p64","x0p66","x0p68","x0p7","x0p72","x0p74","x0p76","x0p78","x0p8","x0p82","x0p84","x0p86","x0p88","x0p9","x0p92","x0p94","x0p96","x0p98","x1p0","x1p02","x1p04","x1p06","x1p08","x1p1","x1p12","x1p14","x1p16","x1p18","x1p2","x1p22","x1p24","x1p26","x1p28","x1p3","x1p32","x1p34","x1p36","x1p38","x1p4","x1p42","x1p44","x1p46","x1p48","x1p5","x1p52","x1p54","x1p56","x1p58","x1p6","x1p62","x1p64","x1p66","x1p68","x1p7","x1p72","x1p74","x1p76","x1p78","x1p8","x1p82","x1p84","x1p86","x1p88","x1p9","x1p92","x1p94","x1p96","x1p98","x2p0"};


// --- BDT Configuration (6 bins for 6 weight files) ---
const int N_BDT_BIN = 6;
Double_t ptBDTbin[N_BDT_BIN+1] = {4.0, 6.0, 8.0, 10.0, 15.0, 25.0, 40.0};
Double_t bdtcut_vals[N_BDT_BIN] = {0.115, 0.114, 0.033, 0.058, 0.001, -0.044}; 

const char *path[N_BDT_BIN] = {
    "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_files_2025/BDT_test/pt6to8/TMVAClassification_BDT.weights.xml",   // 4-6
    "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_files_2025/BDT_test/pt6to8/TMVAClassification_BDT.weights.xml",   // 6-8
    "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_files_2025/BDT_test/pt8to10/TMVAClassification_BDT.weights.xml",  // 8-10
    "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_files_2025/BDT_test/pt10to15/TMVAClassification_BDT.weights.xml", // 10-15
    "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_files_2025/BDT_test/pt15to25/TMVAClassification_BDT.weights.xml", // 15-25 (Bin 4)
    "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_files_2025/BDT_test/pt25to40/TMVAClassification_BDT.weights.xml"  // 25-40 (Bin 5)
};

// =========================================================================
// 2. HELPER FUNCTIONS
// =========================================================================

Double_t GetBDTCut(Double_t pt, Int_t CentBin) {
  Double_t bdtcut = -1.;
  if (CentBin >= 60 && CentBin < 100) {
    for (int i = 0; i < N_BDT_BIN; i++) {
        if (pt >= ptBDTbin[i] && pt < ptBDTbin[i+1]) {
            bdtcut = bdtcut_vals[i];
            break;
        }
    }
  }
  return bdtcut;
}

// =========================================================================
// 3. MAIN ANALYSIS FUNCTION
// =========================================================================

void MC_DCA_significance(TString input_file, int itxtoutFile, TString out_file){

  TH1::SetDefaultSumw2();
  auto start = high_resolution_clock::now();

  // Populate ScaleFactor array (0.4 to 2.0 with 0.02 step)
  for(int i=0; i<=numScaleFactor; ++i) ScaleFactor[i] = 0.4 + i*0.02;

  const char* date = "JaN21";
  const char* type = "Prompt_Official";
  // Updated filename to reflect DCASig
  std::string outfilename = Form("%s/Hist_MC_%s_DCASig_%s_%d" , out_file.Data(),type, date, itxtoutFile);
  TFile* fout = new TFile(Form("%s.root", outfilename.c_str()), "recreate");

  // --- Define Histograms ---
  TH1D* hcent[N_CENTBIN];
  
  // Storing DCA Significance here instead of raw DCA
  TH1D* h_dca[N_CENTBIN][N_PTBIN_OUTPUT]; 
  
  // Mass histogram structure kept as [Cent][pT] (2 loops) as requested
  TH1D* h_dmass[N_CENTBIN][N_PTBIN_OUTPUT]; 
  
  // Storing Shifted DCA Significance here
  TH1D* h_dca_shift[N_CENTBIN][N_PTBIN_OUTPUT][numScaleFactor]; 

  // Helper 3D histogram to find bin indices easily 
  // Note: Using updated 'bins_dca' and 'DCA' arrays (Significance values) for Z axis
  TH3D *h_binning = new TH3D("centbins","",N_CENTBIN,centbinning, N_PTBIN_OUTPUT,ptbinning, bins_dca, DCA);

  for(int icent = 0; icent< N_CENTBIN; icent++){
    hcent[icent] = new TH1D(Form("hcent_%s",label_centbin[icent]), Form("hcent_%s",label_centbin[icent]), 100.0, 0.0, 100.0);

    for(int ipt = 0; ipt<N_PTBIN_OUTPUT; ipt++){
      // Bins are now Significance bins
      h_dca[icent][ipt] = new TH1D(Form("hdcasig_%s_%s", label_centbin[icent], label_pTbin[ipt]), 
                                   Form("hdcasig_%s_%s", label_centbin[icent], label_pTbin[ipt]), bins_dca, DCA);
                                   
      h_dmass[icent][ipt] = new TH1D(Form("Dmass_%s_%s", label_centbin[icent], label_pTbin[ipt]), 
                                     Form("Dmass_%s_%s", label_centbin[icent], label_pTbin[ipt]), 80, 2.1, 2.5);
      
      for(int ix =0; ix < numScaleFactor; ix++){
        h_dca_shift[icent][ipt][ix] = new TH1D(Form("hdcasig_%s_%s_%s", label_centbin[icent], label_pTbin[ipt], xconst[ix]), 
                                               Form("hdcasig_%s_%s_%s", label_centbin[icent], label_pTbin[ipt], xconst[ix]), bins_dca, DCA);
      }
    }
  }

  // --- Input Files ---
  ifstream fpr(Form("%s",input_file.Data()), ios::in);
  if(!fpr.is_open()){
    cout << "List of input files not founded!" << endl;
    return;
  }

  std::vector<TString> file_name_vector;
  string file_chain;
  while(getline(fpr, file_chain)) {
    file_name_vector.push_back(file_chain);
  }

  TChain *tree = new TChain("Dfinder/ntLambdaCtopkpi");
  for (const auto& fname : file_name_vector) {
    cout << "Adding file:--- " << fname << "--- to the chains" << endl;
    tree->Add(fname);
  }

  // --- Tree Variables ---
  const Int_t MAX=20000;
  Int_t centrality = 0;
  Int_t Dsize = 0;
  Int_t Dgen[MAX];
  Float_t Dmass[MAX], Dpt[MAX], Dy[MAX], Dalpha[MAX];
  Float_t ImpactParameter3D[MAX], ImpactParameter3Derror[MAX];
  Float_t Ddtheta[MAX], DsvpvDistance[MAX], DsvpvDisErr[MAX];
  Float_t Dchi2cl[MAX], Dchi2ndf[MAX];
  Float_t Dtrk1Pt[MAX], Dtrk2Pt[MAX], Dtrk3Pt[MAX];
  Float_t Dtrk1Eta[MAX], Dtrk2Eta[MAX], Dtrk3Eta[MAX];
  Float_t Dphi[MAX], Dd0[MAX], Ddxyz[MAX], DvtxZ[MAX], Dlxy[MAX];

  tree->SetBranchAddress("centrality", &centrality);
  tree->SetBranchAddress("Dsize", &Dsize);
  tree->SetBranchAddress("Dgen", Dgen);
  tree->SetBranchAddress("Dmass", Dmass);
  tree->SetBranchAddress("Dpt", Dpt);
  tree->SetBranchAddress("Dphi", Dphi);
  tree->SetBranchAddress("Dy", Dy);
  tree->SetBranchAddress("Dalpha", Dalpha);
  tree->SetBranchAddress("ImpactParameter3D", ImpactParameter3D);
  tree->SetBranchAddress("ImpactParameter3Derror", ImpactParameter3Derror);
  tree->SetBranchAddress("Ddtheta", Ddtheta);
  tree->SetBranchAddress("Dd0", Dd0);
  tree->SetBranchAddress("Ddxyz", Ddxyz);
  tree->SetBranchAddress("DvtxZ", DvtxZ);
  tree->SetBranchAddress("Dlxy", Dlxy);
  tree->SetBranchAddress("DsvpvDistance", DsvpvDistance);
  tree->SetBranchAddress("DsvpvDisErr", DsvpvDisErr);
  tree->SetBranchAddress("Dchi2cl", Dchi2cl);
  tree->SetBranchAddress("Dchi2ndf", Dchi2ndf);
  tree->SetBranchAddress("Dtrk1Pt", Dtrk1Pt);
  tree->SetBranchAddress("Dtrk2Pt", Dtrk2Pt);
  tree->SetBranchAddress("Dtrk3Pt", Dtrk3Pt);
  tree->SetBranchAddress("Dtrk1Eta", Dtrk1Eta);
  tree->SetBranchAddress("Dtrk2Eta", Dtrk2Eta);
  tree->SetBranchAddress("Dtrk3Eta", Dtrk3Eta);

  tree->SetBranchStatus("*", 0);
  for (const auto& p : {"centrality", "Dsize", "Dmass", "Dgen", "Dpt", "Dy", "Dalpha", "ImpactParameter3D", "ImpactParameter3Derror" ,"Ddtheta", "DsvpvDistance", "DsvpvDisErr", "Dchi2cl", "Dchi2ndf", "Dtrk1Pt", "Dtrk2Pt", "Dtrk3Pt", "Dtrk1Eta", "Dtrk2Eta", "Dtrk3Eta"})
    tree->SetBranchStatus(p, 1);

  // --- TMVA Readers ---
  TMVA::Reader *reader[N_CENTBIN][N_BDT_BIN];
  Float_t dlengthsign_, dalpha_, dpt_, dchi2ndf_, dchi2cl_, dautrk1Pt_over_dpt_, dtheta_, dautrk_sumPt_over_dpt_, dautrk_pt_ratio_sum_;
  Float_t log10_dlengthsign_;

  for(int icent =0; icent< N_CENTBIN; icent++){
    for(int ipt = 0; ipt<N_BDT_BIN; ipt++){
      reader[icent][ipt] = new TMVA::Reader( "!Color:!Silent" );
      
      // Variables for Low pT (0 to 3)
      if (ipt <= 3) { 
         reader[icent][ipt]->AddVariable("TMath::Log10(dlengthsign)", &log10_dlengthsign_);
         reader[icent][ipt]->AddVariable("dalpha", &dalpha_);
         reader[icent][ipt]->AddVariable("dpt", &dpt_);
         reader[icent][ipt]->AddVariable("dchi2ndf", &dchi2ndf_);
         reader[icent][ipt]->AddVariable("(dautrk1Pt)/dpt", &dautrk1Pt_over_dpt_);
         reader[icent][ipt]->AddVariable("dtheta", &dtheta_);
      }
      // Variables for High pT (4 and 5)
      else if (ipt == 4 || ipt == 5) { 
         reader[icent][ipt]->AddVariable("TMath::Log10(dlengthsign)", &log10_dlengthsign_);
         reader[icent][ipt]->AddVariable("dalpha", &dalpha_);
         reader[icent][ipt]->AddVariable("dchi2cl", &dchi2cl_);
         reader[icent][ipt]->AddVariable("dtheta", &dtheta_);
         reader[icent][ipt]->AddVariable("(dautrk1Pt+dautrk2Pt+dautrk3Pt)/dpt", &dautrk_sumPt_over_dpt_);
         reader[icent][ipt]->AddVariable("(dautrk1Pt/dautrk2Pt)+(dautrk2Pt/dautrk3Pt)+(dautrk3Pt/dautrk1Pt)", &dautrk_pt_ratio_sum_);
      }
      reader[icent][ipt]->BookMVA(Form("BDT_%d%d", icent, ipt), path[ipt]);
    }
  }

  // --- Event Loop ---
  Int_t nevent = tree->GetEntries();
  cout << "Processing " << nevent << " events..." << endl;

  for (int ievt =0; ievt <nevent ; ievt++){
    tree->GetEntry(ievt);

    if (centrality < min_centbin[0] || centrality >= max_centbin[N_CENTBIN-1]) continue;
    Int_t i_centbin = (h_binning->GetXaxis()->FindBin(centrality))-1;
    if(i_centbin < 0) continue;

    hcent[i_centbin]->Fill(centrality);

    for (int j =0; j < Dsize; j++){

      // 1. Check Output Bin (0-4)
      if (Dpt[j] > max_pTbin[N_PTBIN_OUTPUT-1] || Dpt[j] < min_pTbin[0]) continue;
      Int_t i_pTbin_out = (h_binning->GetYaxis()->FindBin(Dpt[j]))-1;
      
      // Safety Check
      if (i_pTbin_out < 0 || i_pTbin_out >= N_PTBIN_OUTPUT) continue;

      if (Dgen[j] != 23333) continue;
      if (fabs(Dy[j]) > 1.0) continue;
      if (fabs(Dtrk1Eta[j]) > 1.2 || fabs(Dtrk2Eta[j]) > 1.2 || fabs(Dtrk3Eta[j]) > 1.2) continue;
      if (Dpt[j] == 0) continue;
      if (DsvpvDisErr[j] == 0) continue;
      if (TMath::Log10(DsvpvDistance[j] / DsvpvDisErr[j]) < 0.429) continue;
      if (Dalpha[j] > 0.356) continue;

      // 2. Set Variables
      log10_dlengthsign_ = TMath::Log10(DsvpvDistance[j] / DsvpvDisErr[j]);
      if (TMath::IsNaN(log10_dlengthsign_)) continue;
      dalpha_ = Dalpha[j];
      dpt_ = Dpt[j];

      // 3. Determine BDT Bin and Set Specific Variables
      Int_t i_bdt_bin = -1;

      if (i_pTbin_out <= 3) { // Low pT (bins 0-3 match output bins)
         i_bdt_bin = i_pTbin_out; 
         dchi2ndf_ = Dchi2ndf[j];
         dautrk1Pt_over_dpt_ = Dtrk1Pt[j] / Dpt[j];
         dtheta_ = Ddtheta[j];
      } 
      else if (i_pTbin_out == 4) { // High pT (Output Bin 4 covers 15-40)
         // Split logic for BDT selection
         if (Dpt[j] < 25.0) i_bdt_bin = 4; // Use 15-25 Reader
         else i_bdt_bin = 5;               // Use 25-40 Reader

         dchi2cl_ = Dchi2cl[j];
         dtheta_ = Ddtheta[j];
         dautrk_sumPt_over_dpt_ = (Dtrk1Pt[j] + Dtrk2Pt[j] + Dtrk3Pt[j]) / Dpt[j];
         dautrk_pt_ratio_sum_ = (Dtrk1Pt[j]/Dtrk2Pt[j]) + (Dtrk2Pt[j]/Dtrk3Pt[j]) + (Dtrk3Pt[j]/Dtrk1Pt[j]);
      }

      if (i_bdt_bin < 0 || i_bdt_bin >= N_BDT_BIN) continue;

      // 4. Evaluate BDT
      Double_t mvaFi = reader[i_centbin][i_bdt_bin]->EvaluateMVA( Form("BDT_%d%d", i_centbin, i_bdt_bin) );
      
      // Use helper function for cut
      if(mvaFi <= GetBDTCut(Dpt[j], centrality)) continue;

      // 5. Fill Histograms using DCA Significance
      // Safety Check for Division by Zero
      if(ImpactParameter3Derror[j] == 0) continue; 

      // Fill Mass (Just per pT bin)
      h_dmass[i_centbin][i_pTbin_out]->Fill(Dmass[j]);
      
      // Fill Significance
      double dcaSig = ImpactParameter3D[j] / ImpactParameter3Derror[j];
      h_dca[i_centbin][i_pTbin_out]->Fill(dcaSig);

      // Fill Shifted Significance
      for(int i = 0; i< numScaleFactor; i++){
        // Scale Factor applies to the DCA numerator
        double dcaSig_shifted = (ImpactParameter3D[j] * ScaleFactor[i]) / ImpactParameter3Derror[j];
        h_dca_shift[i_centbin][i_pTbin_out][i]->Fill(dcaSig_shifted);
      }

    } // Particle loop
  } // Event loop

  delete tree;

  // Cleanup Readers
  for(int icent=0; icent<N_CENTBIN; icent++){
    for(int ipt = 0; ipt<N_BDT_BIN; ipt++){
      delete reader[icent][ipt];
    }
  }

  fout->cd();
  for(int icent =0; icent< N_CENTBIN; icent++){
    hcent[icent]->Write();
    for(int ipt =0; ipt<N_PTBIN_OUTPUT; ipt++){
      h_dmass[icent][ipt]->Write();
      h_dca[icent][ipt]->Write();

      for(int i=0; i<numScaleFactor; i++){
        h_dca_shift[icent][ipt][i]->Write();
      }
    }
  }

  auto stop = high_resolution_clock::now();
  auto duration = duration_cast<minutes>(stop - start);
  cout << "Total time taken: "<< duration.count() << " minutes" << endl;

  fout->Close();
}


int main(int argc, char **argv)
{
  using namespace std;

  TString inputfile;
  int itxtout;
  TString outfile;

  if(argc == 4) {
      std::cout<<"Processing..."<<std::endl;
      inputfile = argv[1];
      itxtout = atoi(argv[2]);
      outfile = argv[3];
      MC_DCA_significance(inputfile, itxtout, outfile);
  } else {
      std::cout<<"Usage: " << argv[0] << " <input_file_list> <job_index> <output_dir>" << std::endl;
  }
  return 0;
}
