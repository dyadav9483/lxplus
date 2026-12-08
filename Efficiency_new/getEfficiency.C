#include <iostream>
#include <cstdlib>
#include <fstream>
#include <map>
#include <string>
#include <chrono>
#include <ctime>
#include <cstdlib>

#include "TEfficiency.h"
#include "TChain.h"
#include "TFile.h"
#include "TTree.h"
#include "TString.h"
#include "TObjString.h"
#include "TSystem.h"
#include "TROOT.h"
#include "TFileCollection.h"
#include "TF1.h"  // <--- Essential for loading the fit
#include "TH1.h"
#include "TH2.h"
#include "TH3.h"
#include "TMath.h"
#include "TComplex.h"
#include "TMVA/Tools.h"
#include "TMVA/Reader.h"

using namespace std;
using namespace TMVA;
using namespace std::chrono;

// ==========================
// 1. ANALYSIS SETTINGS
// ==========================

const int N_CENTBIN = 1;
Double_t centbinning[N_CENTBIN+1]={60,100};

const int N_CENTBIN_ = 1;
Double_t centbinning_[N_CENTBIN_+1]={60,100};

// --- BDT BINNING (Coarse) ---
const int N_PTBIN = 6;
Double_t min_pTbin[N_PTBIN]={ 4.0 ,6.0, 8.0, 10.0, 15.0, 25.0};
Double_t max_pTbin[N_PTBIN]={ 6.0, 8.0, 10.0, 15.0, 25.0, 40.0};
Double_t ptbinning[N_PTBIN+1]={ 4.0, 6.0, 8.0, 10.0, 15.0, 25.0, 40.0};

// --- EFFICIENCY BINNING (Fine) ---
const int N_PTBIN_ = 12;
Double_t ptbinning_[N_PTBIN_+1]= {4.0, 5.0, 6.0, 7.0, 8.0, 10.0, 12.5, 15.0, 17.5, 20.0, 25.0, 30.0, 40.0};

const int N_DCABIN = 1;
Float_t min_Dcabin[N_DCABIN]={0.0};
Float_t max_Dcabin[N_DCABIN]={100.0};
Double_t dcabinning[N_DCABIN+1]={0.0,100};

TH3D *h_binning = new TH3D("centbins","",N_CENTBIN, centbinning, N_PTBIN, ptbinning, N_DCABIN, dcabinning);

Double_t GetBDTCut(Double_t pt, Int_t centrality) {
  Double_t bdtcut = -1.;
  Double_t bdtcut_30_50[N_PTBIN] = {0.115, 0.114, 0.033, 0.058, 0.001, -0.044};
  Double_t ptBDTbin[N_PTBIN+1] = { 4.0, 6.0, 8.0, 10.0, 15.0, 25.0, 40.0};
  if (centrality >= 60 && centrality < 100) {
    for (int i=0; i<N_PTBIN; i++)  if (ptBDTbin[i]<pt && ptBDTbin[i+1]>pt) bdtcut = bdtcut_30_50[i];
  }
  return bdtcut;
}

// ==========================
// 2. MAIN FUNCTION
// ==========================

void getEfficiency(TString input_file, int itxtoutFile, TString out_file){

  // --- A. LOAD WEIGHT FIT FUNCTION (UPDATED) ---
  // Ensure "Weights_Spline.root" is in the directory or provide full path
  TFile *fWeights = TFile::Open("/afs/cern.ch/user/d/dyadav/LcAna_2023/Efficiency_new/DATA_MC_average/Weights_Final_XErrors.root"); 
  if (!fWeights || fWeights->IsZombie()) { 
      cout << "ERROR: Weights_Spline.root not found! Make sure to run the fit code first." << endl; return; 
  }
  
  // Load the TF1 fit function we saved earlier
  TF1 *f_weight = (TF1*)fWeights->Get("weight_fit");
  if (!f_weight) { 
      cout << "ERROR: 'weight_fit' function not found in file!" << endl; return; 
  }
  cout << "Data/MC Weight Fit loaded successfully." << endl;

  // --- B. DEFINE HISTOGRAMS ---
  TEfficiency* pEff_cent3050 = new TEfficiency("eff_cent3050","Efficiency 30-50%;p_{T}(GeV/c);Efficiency", N_PTBIN_, ptbinning_);

  TH1D *h_pteff = new TH1D("pteff",";pT",N_PTBIN_,ptbinning_);
  h_pteff->Sumw2();

  TH1D *Reco_mass = new TH1D("mass", "mass",80,2.1,2.5);
  TH1D *Gen_mass = new TH1D("mass", "mass",80,2.1,2.5);
  
  
  // Added: Mass histograms for individual pT bins
  TH1D *h_mass_pTbin_Reco[N_PTBIN];
  TH1D *h_mass_pTbin_Gen[N_PTBIN];
  for(int i=0; i<N_PTBIN; i++){
      h_mass_pTbin_Reco[i] = new TH1D(Form("h_mass_pT_%.0f_%.0f", ptbinning[i], ptbinning[i+1]), ";m_{pK#pi} (GeV/c^{2});Entries", 80, 2.1, 2.5);
      h_mass_pTbin_Reco[i]->Sumw2();

      h_mass_pTbin_Gen[i] = new TH1D(Form("h_mass_pT_%.0f_%.0f", ptbinning[i], ptbinning[i+1]), ";m_{pK#pi} (GeV/c^{2});Entries", 80, 2.1, 2.5);
      h_mass_pTbin_Gen[i]->Sumw2();

  }
  
  // Unweighted 1D
  TH1D *h_ptgen_cent3050 = new TH1D("ptgen_cent3050",";pT",N_PTBIN_, ptbinning_);
  h_ptgen_cent3050->Sumw2();
  TH1D *h_ptreco_cent3050 = new TH1D("ptreco_cent3050",";pT",N_PTBIN_, ptbinning_);
  h_ptreco_cent3050->Sumw2();
  TH1D *h_ptreco_cent3050_woBDT = new TH1D("ptreco_cent3050_woBDT",";pT",N_PTBIN_, ptbinning_);
  h_ptreco_cent3050_woBDT->Sumw2();

  // Weighted 1D (For Corrected Efficiency)
  TH1D *h_ptgen_cent3050_weighted = new TH1D("ptgen_cent3050_weighted",";pT (Weighted)",N_PTBIN_, ptbinning_);
  h_ptgen_cent3050_weighted->Sumw2();
  TH1D *h_ptreco_cent3050_weighted = new TH1D("ptreco_cent3050_weighted",";pT (Weighted)",N_PTBIN_, ptbinning_);
  h_ptreco_cent3050_weighted->Sumw2();

  // Unweighted 2D
  TH2D *h_centptreco_withoutBDT = new TH2D("centptreco_withoutBDT",";cent;pT",N_CENTBIN_, centbinning_, N_PTBIN_, ptbinning_);
  h_centptreco_withoutBDT->Sumw2();
  TH2D *h_centptreco = new TH2D("centptreco",";cent;pT",N_CENTBIN_, centbinning_, N_PTBIN_, ptbinning_);
  h_centptreco->Sumw2();
  TH2D *h_centptgen = new TH2D("centptgen",";cent;pT",N_CENTBIN_, centbinning_, N_PTBIN_, ptbinning_);
  h_centptgen->Sumw2();

  // Weighted 2D
  TH2D *h_centptreco_weighted = new TH2D("centptreco_weighted",";cent;pT (Weighted)",N_CENTBIN_, centbinning_, N_PTBIN_, ptbinning_);
  h_centptreco_weighted->Sumw2();
  TH2D *h_centptgen_weighted = new TH2D("centptgen_weighted",";cent;pT (Weighted)",N_CENTBIN_, centbinning_, N_PTBIN_, ptbinning_);
  h_centptgen_weighted->Sumw2();

  TH1::SetDefaultSumw2();
  TH2::SetDefaultSumw2();

  const char* date = "MAY10";
  std::string outfilename = Form("%s/output_Prompt_PtCentEff_%s_%d" , out_file.Data(), date, itxtoutFile);

  ifstream fpr(Form("%s",input_file.Data()), ios::in);
  if(!fpr.is_open()){ cout<< "List of input files not found!" << endl; return; }

  std::vector<TString> file_name_vector;
  string file_chain;
  while(getline(fpr, file_chain)) file_name_vector.push_back(file_chain);

  TChain *tree = new TChain("Dfinder/ntLambdaCtopkpi");
  TChain *tree_gen = new TChain("Dfinder/ntGen");

  for (auto &fname : file_name_vector) {
     cout << "Adding file: " << fname << endl;
     tree->Add(fname);
     tree_gen->Add(fname);
  }
  tree->AddFriend(tree_gen);

  const Int_t MAX=20000;
  Int_t Dsize, Gsize;
  Int_t Dgen[MAX], GisSignal[MAX], GpdgId[MAX], GBAncestorpdgId[MAX];
  Float_t  Gpt[MAX], Gphi[MAX], Geta[MAX], Gy[MAX];
  Int_t centrality;
  Float_t Dpt[MAX], Dphi[MAX], Dmass[MAX], Dy[MAX], Ddca[MAX], Dalpha[MAX];
  Float_t DsvpvDistance[MAX], DsvpvDisErr[MAX], Dchi2cl[MAX], Dchi2ndf[MAX], Ddtheta[MAX];
  Float_t  Gdau1pt[MAX], Gdau2pt[MAX], Gdau3pt[MAX],Gdau1eta[MAX],Gdau2eta[MAX],Gdau3eta[MAX], Dtrk1Pt[MAX], Dtrk2Pt[MAX], Dtrk3Pt[MAX], Dtrk1Eta[MAX], Dtrk2Eta[MAX], Dtrk3Eta[MAX];
  Float_t ephfpAngle[3], ephfmAngle[3], ephfpQ[3], ephfmQ[3], eptkAngle[2], eptkQ[2];

   tree->SetBranchAddress("Dsize", &Dsize);
   tree->SetBranchAddress("Dgen", &Dgen);
   tree->SetBranchAddress("centrality", &centrality);
   tree->SetBranchAddress("Dpt", &Dpt);
   tree->SetBranchAddress("Dphi", &Dphi);
   tree->SetBranchAddress("Ddtheta", &Ddtheta);
   tree->SetBranchAddress("Dmass", &Dmass);
   tree->SetBranchAddress("Dy", &Dy);
   tree->SetBranchAddress("Dalpha", &Dalpha);
   tree->SetBranchAddress("DsvpvDistance", &DsvpvDistance);
   tree->SetBranchAddress("DsvpvDisErr", &DsvpvDisErr);
   tree->SetBranchAddress("Dchi2cl", &Dchi2cl);
   tree->SetBranchAddress("Dchi2ndf", &Dchi2ndf);
   // Momentum (pt) branches
   tree->SetBranchAddress("Gdau1pt", Gdau1pt);
   tree->SetBranchAddress("Gdau2pt", Gdau2pt);
   tree->SetBranchAddress("Gdau3pt", Gdau3pt);
   
   // Pseudorapidity (eta) branches
   tree->SetBranchAddress("Gdau1eta", Gdau1eta);
   tree->SetBranchAddress("Gdau2eta", Gdau2eta);
   tree->SetBranchAddress("Gdau3eta", Gdau3eta);
   tree->SetBranchAddress("Dtrk1Pt", &Dtrk1Pt);
   tree->SetBranchAddress("Dtrk2Pt", &Dtrk2Pt);
   tree->SetBranchAddress("Dtrk3Pt", &Dtrk3Pt);
   tree->SetBranchAddress("Dtrk1Eta", &Dtrk1Eta);
   tree->SetBranchAddress("Dtrk2Eta", &Dtrk2Eta);
   tree->SetBranchAddress("Dtrk3Eta", &Dtrk3Eta);
   tree->SetBranchAddress("Gsize", &Gsize);
   tree->SetBranchAddress("Geta", &Geta);
   tree->SetBranchAddress("Gy", &Gy);
   tree->SetBranchAddress("Gpt", &Gpt);
   tree->SetBranchAddress("GisSignal", &GisSignal);
   tree->SetBranchAddress("GpdgId", &GpdgId);
   tree->SetBranchAddress("GBAncestorpdgId", &GBAncestorpdgId);

   tree->SetBranchStatus("*", 0);
   for (const auto& p : { "Dsize", "Dgen","centrality", "Dpt", "Dphi","Ddtheta", "Dmass", "Dy", "Dalpha", "DsvpvDistance", "DsvpvDisErr", "Dchi2cl",  "Dchi2ndf", "Gdau1pt","Gdau2pt","Gdau3pt","Gdau1eta","Gdau2eta","Gdau3eta","Dtrk1Pt", "Dtrk2Pt" , "Dtrk3Pt" ,"Dtrk1Eta", "Dtrk2Eta", "Dtrk3Eta","Gsize", "Geta","Gy" ,"Gpt", "GisSignal", "GpdgId", "GBAncestorpdgId"})
     tree->SetBranchStatus(p, 1);

   // TMVA Initialization
   const char *path[6]={
     "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_files_2025/BDT_test/pt6to8/TMVAClassification_BDT.weights.xml",
     "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_files_2025/BDT_test/pt6to8/TMVAClassification_BDT.weights.xml",
     "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_files_2025/BDT_test/pt8to10/TMVAClassification_BDT.weights.xml",
     "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_files_2025/BDT_test/pt10to15/TMVAClassification_BDT.weights.xml",
     "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_files_2025/BDT_test/pt15to25/TMVAClassification_BDT.weights.xml",
     "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_files_2025/BDT_test/pt25to40/TMVAClassification_BDT.weights.xml"
   };

   Float_t dlengthsign_, dalpha_, dpt_, dchi2ndf_, dchi2cl_, dautrk1Pt_over_dpt_, dtheta_, dautrk_sumPt_over_dpt_, dautrk_pt_ratio_sum_, log10_dlengthsign_;
   TMVA::Tools::Instance();
   TMVA::Reader *reader[N_CENTBIN][N_PTBIN];

   for(int icent =0; icent< N_CENTBIN; icent++){
     for(int ipt = 0; ipt<N_PTBIN; ipt++){
       reader[icent][ipt] = new TMVA::Reader( "!Color:!Silent" );
       reader[icent][ipt]->AddVariable("TMath::Log10(dlengthsign)", &log10_dlengthsign_);
       reader[icent][ipt]->AddVariable("dalpha", &dalpha_);
       
       if (ipt <= 3) { // Low pT (4-15)
         reader[icent][ipt]->AddVariable("dpt", &dpt_);
         reader[icent][ipt]->AddVariable("dchi2ndf", &dchi2ndf_);
         reader[icent][ipt]->AddVariable("(dautrk1Pt)/dpt", &dautrk1Pt_over_dpt_);
         reader[icent][ipt]->AddVariable("dtheta", &dtheta_);
       } else {        // High pT (15-40)
         reader[icent][ipt]->AddVariable("dchi2cl", &dchi2cl_);
         reader[icent][ipt]->AddVariable("dtheta", &dtheta_);
         reader[icent][ipt]->AddVariable("(dautrk1Pt+dautrk2Pt+dautrk3Pt)/dpt", &dautrk_sumPt_over_dpt_);
         reader[icent][ipt]->AddVariable("(dautrk1Pt/dautrk2Pt)+(dautrk2Pt/dautrk3Pt)+(dautrk3Pt/dautrk1Pt)", &dautrk_pt_ratio_sum_);
       }
       reader[icent][ipt]->BookMVA(Form("BDT_%d%d", icent, ipt), path[ipt]);
     }
   }

   Int_t nevent =tree->GetEntries();
   cout << "Total Events: " << nevent << endl;

   // ================== RECO LOOP ==================
   for (int ievt =0; ievt < nevent; ievt++) {
       tree->GetEntry(ievt);
       if(ievt%1000==0) printf("RECOLOOP: %d\n", ievt);
       if (centrality < 60 || centrality >= 100) continue;

       Int_t i_centbin = (h_binning->GetXaxis()->FindBin(centrality))-1;

       for(int j = 0; j< Dsize; j++){
         if (Dpt[j] > max_pTbin[N_PTBIN-1] || Dpt[j] < min_pTbin[0]) continue;
         Int_t i_pTbin = (h_binning->GetYaxis()->FindBin(Dpt[j]))-1;

         if (Dgen[j] != 23333) continue;
         if (fabs(Dy[j]) > 1.0) continue;
         if (fabs(Dtrk1Eta[j]) > 1.2 || fabs(Dtrk2Eta[j]) > 1.2 || fabs(Dtrk3Eta[j]) > 1.2) continue;
         if (DsvpvDisErr[j] == 0) continue;
         if (Dtrk1Pt[j] == 0 || Dtrk2Pt[j] == 0 || Dtrk3Pt[j] == 0) continue;
         if (Dalpha[j] > 0.356) continue;
         log10_dlengthsign_ = TMath::Log10(DsvpvDistance[j] / DsvpvDisErr[j]);
         if (log10_dlengthsign_ < 0.429 || TMath::IsNaN(log10_dlengthsign_)) continue;

         // BDT Vars
         dalpha_ = Dalpha[j]; dpt_ = Dpt[j]; dtheta_ = Ddtheta[j];
         if (i_pTbin <= 3) {
           dchi2ndf_ = Dchi2ndf[j];
           dautrk1Pt_over_dpt_ = Dtrk1Pt[j] / Dpt[j];
         } else {
           dchi2cl_ = Dchi2cl[j];
           dautrk_sumPt_over_dpt_ = (Dtrk1Pt[j] + Dtrk2Pt[j] + Dtrk3Pt[j]) / Dpt[j];
           dautrk_pt_ratio_sum_ = (Dtrk1Pt[j]/Dtrk2Pt[j]) + (Dtrk2Pt[j]/Dtrk3Pt[j]) + (Dtrk3Pt[j]/Dtrk1Pt[j]);
         }

         h_ptreco_cent3050_woBDT->Fill(Dpt[j]);
         h_centptreco_withoutBDT->Fill(centrality,Dpt[j]);

         double mvaFi = reader[i_centbin][i_pTbin]->EvaluateMVA(Form("BDT_%d%d",i_centbin, i_pTbin));
         
         if(mvaFi > GetBDTCut(Dpt[j],centrality)){
           // === CONTINUOUS WEIGHTING ===
           // Use Eval to get precise weight for this specific pT
           //double weight = f_weight->Eval(Dpt[j]);
	   double weight = 1;
	   //cout<<"Reco = "<<weight<<endl;
           // Safety clamp (optional but good practice)
           //if(weight < 0) weight = 0; 
	   	   
           // Fill Unweighted
           h_ptreco_cent3050->Fill(Dpt[j]);
           h_centptreco->Fill(centrality, Dpt[j]);
           pEff_cent3050->Fill(true, Dpt[j]);

           // Fill Weighted (This will differ from unweighted!)
           h_ptreco_cent3050_weighted->Fill(Dpt[j], weight);
           h_centptreco_weighted->Fill(centrality, Dpt[j], weight);
	   Reco_mass->Fill(Dmass[j]);
           
           // Added: Fill mass in specific pT bin
           if (i_pTbin >= 0 && i_pTbin < N_PTBIN) {
	     h_mass_pTbin_Reco[i_pTbin]->Fill(Dmass[j]);
           }
	   
	 }
       }
   }

   // ================== GEN LOOP ==================
   for(int i=0;i<nevent;i++) {
     tree->GetEntry(i);
     if (centrality >= 100 || centrality < 60) continue;
     if(i%1000==0) printf("GENLOOP: %d\n", i);

     for(int j=0;j<Gsize;j++) {
       //if (fabs(Gy[j]) > 1.0 ) continue;
       // if (Gpt[j] > max_pTbin[N_PTBIN-1] || Gpt[j] < min_pTbin[0]) continue;

	 if (GisSignal[j]<15 || GisSignal[j]> 16) continue;
         if (fabs(GpdgId[j]) != 4122)   continue;
	 
	 if (Gdau1pt[j]<1.00) continue;
	 if (Gdau2pt[j]<1.00) continue;
	 if (Gdau3pt[j]<1.00) continue;
	 
	 if (fabs(Gdau1eta[j]) > 1.2 ) continue;
	 if (fabs(Gdau2eta[j]) > 1.2 ) continue;
	 if (fabs(Gdau3eta[j]) > 1.2 ) continue;
	 
	 
         // === CONTINUOUS WEIGHTING ===
         //double weight = f_weight->Eval(Gpt[j]);
	 double weight = 1;
	 if(weight < 0) weight = 1;
	 cout<<weight<<endl;
         h_ptgen_cent3050->Fill(Gpt[j]); 
         h_centptgen->Fill(centrality, Gpt[j]);
         pEff_cent3050->Fill(false, Gpt[j]);

         // Fill Weighted
         h_ptgen_cent3050_weighted->Fill(Gpt[j], weight);
         h_centptgen_weighted->Fill(centrality, Gpt[j], weight);
	 Gen_mass->Fill(Dmass[j]);
	 
	 // Added: Fill mass in specific pT bin
	 
	 //if (Gpt[j] > max_pTbin[N_PTBIN-1] || Gpt[j] < min_pTbin[0]) continue;
         Int_t i_pTbin_gen = (h_binning->GetYaxis()->FindBin(Gpt[j]))-1;
	 if (i_pTbin_gen >= 0 && i_pTbin_gen < N_PTBIN) {
           h_mass_pTbin_Gen[i_pTbin_gen]->Fill(2.286); 
         }

     }
   }

   TFile *fout = new TFile(Form("%s.root", outfilename.c_str()),"recreate");
   
   // Write Unweighted
   h_ptgen_cent3050->Write();
   h_ptreco_cent3050->Write();
   h_ptreco_cent3050_woBDT->Write();
   h_centptreco_withoutBDT->Write();
   h_centptreco->Write();
   h_centptgen->Write();
   pEff_cent3050->Write();
   Reco_mass->Write();
   // Write Weighted (Corrected)
   h_ptgen_cent3050_weighted->Write();
   h_ptreco_cent3050_weighted->Write();
   h_centptreco_weighted->Write();
   h_centptgen_weighted->Write();

   //Reco_mass->Write();
      // Added: Write mass histograms into a separate folder
   TDirectory *dirMassReco = fout->mkdir("MassDistributions_pT_Reco");
   dirMassReco->cd();
   for(int i=0; i<N_PTBIN; i++){
     h_mass_pTbin_Reco[i]->Write();

   }

      // Added: Write mass histograms into a separate folder
   TDirectory *dirMassGen = fout->mkdir("MassDistributions_pT_Gen");
dirMassGen->cd();
   for(int i=0; i<N_PTBIN; i++){
     h_mass_pTbin_Gen[i]->Write();

   }

   

   
   fout->Close();
   cout << "Analysis Done. Weighted output saved." << endl;
}

int main(int argc, char **argv) {
  if(argc == 4) {
    getEfficiency(argv[1], atoi(argv[2]), argv[3]);
  } else {
    std::cout << "Usage: ./program [input_list] [job_id] [output_dir]" << std::endl;
  }
  return 0;
}
