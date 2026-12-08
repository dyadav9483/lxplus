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
#include "TF1.h"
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

const int N_CENTBIN = 1;
Int_t min_centbin[N_CENTBIN]={60};
Int_t max_centbin[N_CENTBIN]={100};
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
Double_t ptbinning_[N_PTBIN_+1]= {4.0,5.0, 6.0,7.0, 8.0, 10.0, 12.5, 15.0, 17.5, 20.0, 25.0, 30.0, 40.0};

const int N_DCABIN = 1;
Float_t min_Dcabin[N_DCABIN]={0.0};
Float_t max_Dcabin[N_DCABIN]={100.0};
TString label_Dcabin[N_DCABIN]={"0to100"};
TString Dcabin[N_DCABIN]={"0 < dcaSig < 100"};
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


void getEfficiency_pt_weighted(TString input_file, int itxtoutFile, TString out_file){

  // --- 1. LOAD WEIGHTS ---
  TFile *fWeights = TFile::Open("/afs/cern.ch/user/d/dyadav/LcAna_2023/Efficiency_new/DATA_MC_average/Data_MC_Ratio_Result.root");
  if (!fWeights || fWeights->IsZombie()) { cout << "ERROR: Weight file not found!" << endl; return; }
  
  TH1D *h_weights = (TH1D*)fWeights->Get("hRatio_DataMC");
  if (!h_weights) { cout << "ERROR: hRatio_DataMC not found!" << endl; return; }
  h_weights->SetDirectory(0); // Detach memory
  fWeights->Close();
  cout << "Weights loaded successfully." << endl;

  // --- 2. DEFINE HISTOGRAMS ---
  TEfficiency* pEff_cent3050 = new TEfficiency("eff_cent3050","Efficiency 30-50%;p_{T}(GeV/c);Efficiency", N_PTBIN_, ptbinning_);

  TH1D *h_pteff = new TH1D("pteff",";pT",N_PTBIN_,ptbinning_);
  h_pteff->Sumw2();

  // Unweighted 1D
  TH1D *h_ptgen_cent3050 = new TH1D("ptgen_cent3050",";pT",N_PTBIN_, ptbinning_);
  h_ptgen_cent3050->Sumw2();
  TH1D *h_ptreco_cent3050 = new TH1D("ptreco_cent3050",";pT",N_PTBIN_, ptbinning_);
  h_ptreco_cent3050->Sumw2();
  TH1D *h_ptreco_cent3050_woBDT = new TH1D("ptreco_cent3050_woBDT",";pT",N_PTBIN_, ptbinning_);
  h_ptreco_cent3050_woBDT->Sumw2();

  // Weighted 1D (ADDED)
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

  // Weighted 2D (ADDED)
  TH2D *h_centptreco_weighted = new TH2D("centptreco_weighted",";cent;pT (Weighted)",N_CENTBIN_, centbinning_, N_PTBIN_, ptbinning_);
  h_centptreco_weighted->Sumw2();
  TH2D *h_centptgen_weighted = new TH2D("centptgen_weighted",";cent;pT (Weighted)",N_CENTBIN_, centbinning_, N_PTBIN_, ptbinning_);
  h_centptgen_weighted->Sumw2();

  TH1::StatOverflows(kTRUE);
  TH2::StatOverflows(kTRUE);
  TH3::StatOverflows(kTRUE);

  TH1::SetDefaultSumw2();
  TH2::SetDefaultSumw2();
  TH3::SetDefaultSumw2();

  const char* date = "MAY10";
  std::string outfilename = Form("%s/output_Prompt_PtCentEff_%s_%d" , out_file.Data(), date, itxtoutFile);

  TString Str;
  ifstream fpr(Form("%s",input_file.Data()), ios::in);

  if(!fpr.is_open()){
    cout<< "List of input files not found!" << endl;
    return;
  }

  auto start = high_resolution_clock::now();

  std::vector<TString> file_name_vector;
  string file_chain;
  while(getline(fpr, file_chain))
   {
     file_name_vector.push_back(file_chain);
   }

  TChain *tree = new TChain("Dfinder/ntLambdaCtopkpi");
  TChain *tree_gen = new TChain("Dfinder/ntGen");

  for (std::vector<TString>::iterator listIterator = file_name_vector.begin(); listIterator != file_name_vector.end(); listIterator++)
   {
     TFile *file = TFile::Open(*listIterator);
     cout << "Adding file:--- " << *listIterator << "--- to the chains" << endl;
     tree->Add(*listIterator);
     tree_gen->Add(*listIterator);
   }
  tree->AddFriend(tree_gen);

  const Int_t MAX=20000;
  float D_mass = 0;
  Int_t Dsize, Gsize;
  Int_t Dgen[MAX], GisSignal[MAX], GpdgId[MAX], GBAncestorpdgId[MAX];
  Float_t  Gpt[MAX], Gphi[MAX], Geta[MAX];
  Float_t Gy[MAX];
  Int_t centrality;
  Float_t ephfpAngle[3];
  Float_t ephfmAngle[3];
  Float_t ephfpQ[3];
  Float_t ephfmQ[3];
  Float_t eptkAngle[2];
  Float_t eptkQ[2];
  Float_t Dpt[MAX];
  Float_t Dphi[MAX];
  Float_t Dmass[MAX];
  Float_t Dy[MAX];
  Float_t Ddca[MAX];
  Float_t Dalpha[MAX];
  Float_t DsvpvDistance[MAX];
  Float_t DsvpvDisErr[MAX];
  Float_t Dchi2cl[MAX];
  Float_t Dchi2ndf[MAX];
  Float_t Dtrk1Pt[MAX];
  Float_t Dtrk2Pt[MAX];
  Float_t Dtrk3Pt[MAX];
  Float_t Dtrk1Eta[MAX];
  Float_t Dtrk2Eta[MAX];
  Float_t Dtrk3Eta[MAX];
  Float_t Ddtheta[MAX];

   tree->SetBranchAddress("Dsize", &Dsize);
   tree->SetBranchAddress("Dgen", &Dgen);
   tree->SetBranchAddress("centrality", &centrality);
   tree->SetBranchAddress("ephfpAngle", &ephfpAngle);
   tree->SetBranchAddress("ephfmAngle", &ephfmAngle);
   tree->SetBranchAddress("ephfpQ", &ephfpQ);
   tree->SetBranchAddress("ephfmQ", &ephfmQ);
   tree->SetBranchAddress("eptkAngle", &eptkAngle);
   tree->SetBranchAddress("eptkQ", &eptkQ);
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
   for (const auto& p : { "Dsize", "Dgen","centrality", "ephfpAngle", "ephfmAngle", "ephfpQ", "ephfmQ", "eptkAngle", "eptkQ", "Dpt", "Dphi","Ddtheta", "Dmass", "Dy", "RunNo", "LumiNo" ,"Dalpha", "DsvpvDistance", "DsvpvDisErr", "Dchi2cl",  "Dchi2ndf", "Dtrk1Pt", "Dtrk2Pt" , "Dtrk3Pt" ,"Dtrk1Eta", "Dtrk2Eta", "Dtrk3Eta","Gsize", "Geta","Gy" ,"Gpt", "GisSignal", "GpdgId", "GBAncestorpdgId"})
     tree->SetBranchStatus(p, 1);

   const char *path[6]={
     "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_files_2025/BDT_test/pt6to8/TMVAClassification_BDT.weights.xml",
     "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_files_2025/BDT_test/pt6to8/TMVAClassification_BDT.weights.xml",
     "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_files_2025/BDT_test/pt8to10/TMVAClassification_BDT.weights.xml",
     "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_files_2025/BDT_test/pt10to15/TMVAClassification_BDT.weights.xml",
     "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_files_2025/BDT_test/pt15to25/TMVAClassification_BDT.weights.xml",
     "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_files_2025/BDT_test/pt25to40/TMVAClassification_BDT.weights.xml"
   };

   Float_t dlengthsign_, dalpha_, dpt_, dchi2ndf_, dchi2cl_, dautrk1Pt_over_dpt_, dtheta_, dautrk_sumPt_over_dpt_, dautrk_pt_ratio_sum_;
   Float_t log10_dlengthsign_;

   TMVA::Tools::Instance();
   TMVA::Reader *reader[N_CENTBIN][N_PTBIN];

   for(int icent =0; icent< N_CENTBIN; icent++){
     for(int ipt = 0; ipt<N_PTBIN; ipt++){
       reader[icent][ipt] = new TMVA::Reader( "!Color:!Silent" );
     }
   }

   for(int icent =0; icent< N_CENTBIN; icent++){
     for(int ipt = 0; ipt<N_PTBIN; ipt++){

       if (ipt == 0 || ipt == 1) { // pt 6 to 8
         reader[icent][ipt]->AddVariable("TMath::Log10(dlengthsign)", &log10_dlengthsign_);
         reader[icent][ipt]->AddVariable("dalpha", &dalpha_);
         reader[icent][ipt]->AddVariable("dpt", &dpt_);
         reader[icent][ipt]->AddVariable("dchi2ndf", &dchi2ndf_);
         reader[icent][ipt]->AddVariable("(dautrk1Pt)/dpt", &dautrk1Pt_over_dpt_);
         reader[icent][ipt]->AddVariable("dtheta", &dtheta_);
         reader[icent][ipt]->BookMVA(Form("BDT_%d%d", icent, ipt), path[ipt]);
       }
       else if (ipt == 2) { // pt 8 to 10
         reader[icent][ipt]->AddVariable("TMath::Log10(dlengthsign)", &log10_dlengthsign_);
         reader[icent][ipt]->AddVariable("dalpha", &dalpha_);
         reader[icent][ipt]->AddVariable("dpt", &dpt_);
         reader[icent][ipt]->AddVariable("dchi2ndf", &dchi2ndf_);
         reader[icent][ipt]->AddVariable("(dautrk1Pt)/dpt", &dautrk1Pt_over_dpt_);
         reader[icent][ipt]->AddVariable("dtheta", &dtheta_);
         reader[icent][ipt]->BookMVA(Form("BDT_%d%d", icent, ipt), path[ipt]);
       }
       else if (ipt == 3) { // pt 10 to 15
         reader[icent][ipt]->AddVariable("TMath::Log10(dlengthsign)", &log10_dlengthsign_);
         reader[icent][ipt]->AddVariable("dalpha", &dalpha_);
         reader[icent][ipt]->AddVariable("dpt", &dpt_);
         reader[icent][ipt]->AddVariable("dchi2ndf", &dchi2ndf_);
         reader[icent][ipt]->AddVariable("(dautrk1Pt)/dpt", &dautrk1Pt_over_dpt_);
         reader[icent][ipt]->AddVariable("dtheta", &dtheta_);
         reader[icent][ipt]->BookMVA(Form("BDT_%d%d", icent, ipt), path[ipt]);
       }
       else if (ipt == 4) { // pt 15 to 25
         reader[icent][ipt]->AddVariable("TMath::Log10(dlengthsign)", &log10_dlengthsign_);
         reader[icent][ipt]->AddVariable("dalpha", &dalpha_);
         reader[icent][ipt]->AddVariable("dchi2cl", &dchi2cl_);
         reader[icent][ipt]->AddVariable("dtheta", &dtheta_);
         reader[icent][ipt]->AddVariable("(dautrk1Pt+dautrk2Pt+dautrk3Pt)/dpt", &dautrk_sumPt_over_dpt_);
         reader[icent][ipt]->AddVariable("(dautrk1Pt/dautrk2Pt)+(dautrk2Pt/dautrk3Pt)+(dautrk3Pt/dautrk1Pt)", &dautrk_pt_ratio_sum_);
         reader[icent][ipt]->BookMVA(Form("BDT_%d%d", icent, ipt), path[ipt]);
       }
       else if (ipt == 5) { // pt 25 to 40
         reader[icent][ipt]->AddVariable("TMath::Log10(dlengthsign)", &log10_dlengthsign_);
         reader[icent][ipt]->AddVariable("dalpha", &dalpha_);
         reader[icent][ipt]->AddVariable("dchi2cl", &dchi2cl_);
         reader[icent][ipt]->AddVariable("dtheta", &dtheta_);
         reader[icent][ipt]->AddVariable("(dautrk1Pt+dautrk2Pt+dautrk3Pt)/dpt", &dautrk_sumPt_over_dpt_);
         reader[icent][ipt]->AddVariable("(dautrk1Pt/dautrk2Pt)+(dautrk2Pt/dautrk3Pt)+(dautrk3Pt/dautrk1Pt)", &dautrk_pt_ratio_sum_);
         reader[icent][ipt]->BookMVA(Form("BDT_%d%d", icent, ipt), path[ipt]);
       }
     }
   }

   Int_t nevent =tree->GetEntries();
   std::cout<<"nevent="<<nevent<<std::endl;

   // ================== RECO LOOP ==================
   for (int ievt =0; ievt < nevent; ievt++)
     {
       tree->GetEntry(ievt);

       if(ievt%1000==0)
         printf("current entry of RECOLOOP = %lld out of %lld : %.3f %%\n", ievt, nevent, (Double_t)ievt / nevent * 100);

       if (centrality < 60 || centrality >= 100) continue;

       Int_t i_centbin = (h_binning->GetXaxis()->FindBin(centrality))-1;
       Int_t np = Dsize;

       for(int j = 0; j< np; j++){

         Int_t i_pTbin = (h_binning->GetYaxis()->FindBin(Dpt[j]))-1;

         if (Dgen[j] != 23333) continue;
         if (fabs(Dy[j]) > 1.0) continue;
         if (fabs(Dtrk1Eta[j]) > 1.2) continue;
         if (fabs(Dtrk2Eta[j]) > 1.2) continue;
         if (fabs(Dtrk3Eta[j]) > 1.2) continue;

         if (Dpt[j] > max_pTbin[N_PTBIN-1] || Dpt[j] < min_pTbin[0]) continue;
         if (Ddca[j] > max_Dcabin[N_DCABIN-1] || Ddca[j] < min_Dcabin[0]) continue;

         if (DsvpvDisErr[j] == 0) continue;
         if (Dtrk1Pt[j] == 0) continue;
         if (Dtrk2Pt[j] == 0) continue;
         if (Dtrk3Pt[j] == 0) continue;
         if (Dpt[j] == 0) continue;
         if (TMath::Log10(DsvpvDistance[j] / DsvpvDisErr[j]) < 0.429) continue;
         if (Dalpha[j] > 0.356) continue;

         log10_dlengthsign_ = TMath::Log10(DsvpvDistance[j] / DsvpvDisErr[j]);
         if (TMath::IsNaN(log10_dlengthsign_)) continue;

         dalpha_ = Dalpha[j];
         dpt_ = Dpt[j];

         // Set variables based on pT bin
         if (i_pTbin == 0 || i_pTbin == 1 || i_pTbin == 2 || i_pTbin == 3) {
           dchi2ndf_ = Dchi2ndf[j];
           dautrk1Pt_over_dpt_ = Dtrk1Pt[j] / Dpt[j];
           dtheta_ = Ddtheta[j];
         }
         else if (i_pTbin == 4 || i_pTbin == 5) {
           dchi2cl_ = Dchi2cl[j];
           dtheta_ = Ddtheta[j];
           dautrk_sumPt_over_dpt_ = (Dtrk1Pt[j] + Dtrk2Pt[j] + Dtrk3Pt[j]) / Dpt[j];
           dautrk_pt_ratio_sum_ = (Dtrk1Pt[j]/Dtrk2Pt[j]) + (Dtrk2Pt[j]/Dtrk3Pt[j]) + (Dtrk3Pt[j]/Dtrk1Pt[j]);
         }

         Int_t i_ybin = (h_binning->GetZaxis()->FindBin(Ddca[j]))-1;

         double mvaFi = reader[i_centbin][i_pTbin]->EvaluateMVA(Form("BDT_%d%d",i_centbin, i_pTbin));
         h_ptreco_cent3050_woBDT->Fill(Dpt[j]);
         h_centptreco_withoutBDT->Fill(centrality,Dpt[j]);

         if(mvaFi > GetBDTCut(Dpt[j],centrality)){

           // === CALCULATE WEIGHT ===
           double weight = 1.0;
           int bin = h_weights->FindBin(Dpt[j]);
           if(bin > 0 && bin <= h_weights->GetNbinsX()) {
               weight = h_weights->GetBinContent(bin);
           }

	   cout<<weight<<endl;
	   
           // === FILL UNWEIGHTED ===
           h_ptreco_cent3050->Fill(Dpt[j]);
           h_centptreco->Fill(centrality,Dpt[j]);
           pEff_cent3050->Fill(true, Dpt[j]);

           // === FILL WEIGHTED (ADDED) ===
           h_ptreco_cent3050_weighted->Fill(Dpt[j], weight);
           h_centptreco_weighted->Fill(centrality, Dpt[j], weight);
         }
       }
     }

   // ================== GEN LOOP ==================
   Int_t n_entries = tree->GetEntries();
   for(int i=0;i<n_entries;i++) {
     tree->GetEntry(i);
     if (centrality >= 100) continue;

     if(i%1000==0)
       printf("current entry of GENLOOP = %lld out of %lld : %.3f %%\n", i, n_entries, (Double_t)i / n_entries * 100);

     Int_t ngen=Gsize;

     for(int j=0;j<ngen;j++)
       {
         if (fabs(Gy[j]) > 1.0 ) continue;
         if (Gpt[j] > max_pTbin[N_PTBIN-1] || Gpt[j] < min_pTbin[0]) continue;
         if (GisSignal[j]<15 || GisSignal[j]> 16) continue;
         if (fabs(GpdgId[j]) != 4122)   continue;

         // === CALCULATE WEIGHT ===
         double weight = 1.0;
         int bin = h_weights->FindBin(Gpt[j]);
         if(bin > 0 && bin <= h_weights->GetNbinsX()) {
             weight = h_weights->GetBinContent(bin);
         }

         if(centrality>=60 && centrality<100){
             h_ptgen_cent3050->Fill(Gpt[j]); // Unweighted
             h_ptgen_cent3050_weighted->Fill(Gpt[j], weight); // Weighted
         }

         h_centptgen->Fill(centrality, Gpt[j]); // Unweighted
         h_centptgen_weighted->Fill(centrality, Gpt[j], weight); // Weighted

         pEff_cent3050->Fill(false, Gpt[j]);
       }
   }

   TFile *fout = new TFile(Form("%s.root", outfilename.c_str()),"recreate");
   fout->cd();

   h_ptgen_cent3050->Write();
   h_ptreco_cent3050->Write();
   h_ptreco_cent3050_woBDT->Write();
   h_centptreco_withoutBDT->Write();
   h_centptreco->Write();
   h_centptgen->Write();
   pEff_cent3050->Write();

   // Write Weighted Histograms
   h_ptgen_cent3050_weighted->Write();
   h_ptreco_cent3050_weighted->Write();
   h_centptreco_weighted->Write();
   h_centptgen_weighted->Write();

   fout->Close();

}

int main(int argc, char **argv)
{
  using namespace std;

  TString inputfile;
  int itxtout;
  TString outfile;

  if(argc == 1)
    {
      std::cout<<"You did not pass any argument to the code other than the program name"<<std::endl;
      std::cout<<"You need to pass 4 arguments including the program name"<<std::endl;
    }

  if(argc >=1 && argc <=3)
    {
      std::cout<<"Only "<<argc<<" arguments you have given including the program name"<<std::endl;
      std::cout<<"You need to pass 4 arguments including the program name"<<std::endl;
    }

  if(argc == 4)
    {
      std::cout<<std::endl;
      std::cout<<"You have given 4 arguments including the program name;  Your program will run"<<std::endl;
      std::cout<<std::endl;

    inputfile = argv[1];
      itxtout = atoi(argv[2]);
      outfile = argv[3];

      getEfficiency_pt_weighted(inputfile, itxtout, outfile);
    }
  return 0;
}
