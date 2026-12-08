#include <cstdlib>
#include <iostream>
#include <fstream>
#include <map>
#include <string>
#include <chrono>
#include <ctime>
#include <cstdlib>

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


Double_t GetBDTCut(Double_t pt, Int_t CentBin) {
  Double_t bdtcut = -1.;
  const int PTBIN = 5;


  
  //for S/S_error                                                                                               
           
  Double_t bdtcut_30_50[PTBIN] = {0.15, 0.07, 0.04, 0.01, 0.02};

  Double_t ptBDTbin[PTBIN+1] = { 6.0, 8.0, 10.0, 15.0, 25.0, 40.0};

  if (CentBin >= 30 && CentBin < 50) {
    for (int i=0; i<PTBIN; i++)  if (ptBDTbin[i]<pt && ptBDTbin[i+1]>pt) bdtcut = bdtcut_30_50[i];
  }
 
 return bdtcut;
}




void MC_DCA(TString input_file, int itxtoutFile, TString out_file){

  TH1::SetDefaultSumw2();

  auto start = high_resolution_clock::now();  

  //********* Things to change **************
  const char* date = "Apr16";
  const char* type = "Prompt_Official";
  std::string outfilename = Form("%s/Hist_MC_%s_DCA_%s_%d" , out_file.Data(),type, date, itxtoutFile);
  TFile* fout = new TFile(Form("%s.root", outfilename.c_str()), "recreate");
  //*****************************************

  const int N_CENTBIN = 1;
  Int_t min_centbin[N_CENTBIN]={ 30};
  Int_t max_centbin[N_CENTBIN]={ 50};
  Double_t centbinning[N_CENTBIN+1]={30, 50};
  const char* label_centbin[N_CENTBIN]={ "cent30to50"};
  const char* centbin[N_CENTBIN]={ "30 <= cent < 50 %"};
  //const char * centlabel[PTBIN] = {"cent3050", "cent3050", "cent3050", "cent3050", "cent3050", "cent3050",};
  //const char * centlabel[PTBIN] = {cent, cent, cent, cent, cent, cent };
  
  const int PTBIN = 5;
  Float_t min_pTbin[PTBIN]={6.0,8.0,10.0,15.0, 25.0};
  Float_t max_pTbin[PTBIN]={8.0,10.0,15.0,25.0, 40.0};
  Double_t ptbinning[PTBIN+1]={6.0, 8.0, 10.0, 15.0, 25.0, 40.0};
  const char* label_pTbin[PTBIN]={"pT6to8","pT8to10","pT10to15","pT15to25", "pT25to40"};
  TString pTbin[PTBIN]={"6.0 < pT < 8.0","8.0 < pT < 10.0 GeV","10.0 < pT < 15.0 GeV","15.0 < pT < 25.0 GeV", "25.0 < pT < 40.0"};

  
  //const int bins_dca = 11;
  //Double_t  DCA[bins_dca+1]={0.0, 0.002, 0.004, 0.006, 0.008, 0.01, 0.012, 0.016, 0.022, 0.03, 0.05, 0.12};

  /*const Int_t bins_dca = 7;
  Double_t  DCA[bins_dca+1]={0.0, 0.003, 0.006, 0.009, 0.012, 0.016, 0.03, 0.12};
  const char*label_dca[bins_dca]={"dca_0to0p003", "dca_0p003to0p006", "dca_0p006to0p009", "dca_0p009to0p012", "dca_0p012to0p016", "dca_0p016to0p03", "dca_0p03to0p12"};
  */

  const Int_t bins_dca = 5;
  Double_t  DCA[bins_dca+1]={0.0, 0.004, 0.008, 0.012, 0.02, 0.12};
  const char*label_dca[bins_dca]={"dca_0to0p004", "dca_0p004to0p008", "dca_0p008to0p012", "dca_0p012to0p02", "dca_0p02to0p12"};

  
  const Int_t numScaleFactor = 100;
  Double_t  ScaleFactor[numScaleFactor+1] = {0.5, 0.51, 0.52, 0.53, 0.54, 0.55, 0.56, 0.57, 0.58, 0.59, 0.6, 0.61, 0.62, 0.63, 0.64, 0.65, 0.66, 0.67, 0.68, 0.69, 0.7, 0.71, 0.72, 0.73, 0.74, 0.75, 0.76, 0.77, 0.78, 0.79, 0.8, 0.81, 0.82, 0.83, 0.84, 0.85, 0.86, 0.87, 0.88, 0.89, 0.9, 0.91, 0.92, 0.93, 0.94, 0.95, 0.96, 0.97, 0.98, 0.99, 1.0, 1.01, 1.02, 1.03, 1.04, 1.05, 1.06, 1.07, 1.08, 1.09, 1.1, 1.11, 1.12, 1.13, 1.14, 1.15, 1.16, 1.17, 1.18, 1.19, 1.2, 1.21, 1.22, 1.23, 1.24, 1.25, 1.26, 1.27, 1.28, 1.29, 1.3, 1.31, 1.32, 1.33, 1.34, 1.35, 1.36, 1.37, 1.38, 1.39, 1.4, 1.41, 1.42, 1.43, 1.44, 1.45, 1.46, 1.47, 1.48, 1.49, 1.5};
  const char* xconst[numScaleFactor+1] = {"x0p5","x0p51","x0p52","x0p53", "x0p54", "x0p55", "x0p56", "x0p57", "x0p58", "x0p59", "x0p6","x0p61", "x0p62","x0p63", "x0p64", "x0p65", "x0p66", "x0p67", "x0p68", "x0p69", "x0p7","x0p71", "x0p72", "x0p73", "x0p74", "x0p75", "x0p76", "x0p77", "x0p78", "x0p79", "x0p8", "x0p81", "x0p82", "x0p83", "x0p84", "x0p85", "x0p86", "x0p87", "x0p88", "x0p89", "x0p9", "x0p91", "x0p92", "x0p93", "x0p94", "x0p95", "x0p96", "x0p97", "x0p98", "x0p99", "x1p0","x1p01","x1p02","x1p03","x1p04","x1p05","x1p06","x1p07","x1p08","x1p09","x1p1", "x1p11","x1p12","x1p13","x1p14","x1p15","x1p16","x1p17","x1p18","x1p19", "x1p2", "x1p21","x1p22","x1p23","x1p24","x1p25","x1p26","x1p27","x1p28","x1p29","x1p3", "x1p31","x1p32","x1p33","x1p34","x1p35","x1p36","x1p37","x1p38","x1p39","x1p4", "x1p41","x1p42","x1p43","x1p44","x1p45","x1p46","x1p47","x1p48","x1p49","x1p5"};
  
  TH1D* hcent[N_CENTBIN];
  TH1D*h_dmass[N_CENTBIN][PTBIN];
  //TH1D*h_phimass[N_CENTBIN][PTBIN];
  TH1D* h_dca[N_CENTBIN][PTBIN];
  TH1D* h_dca_shift[N_CENTBIN][PTBIN][numScaleFactor];
  
  std::string filePath;
  TDirectory * Tout[PTBIN];



  Double_t mvaFi=0.0;
  
  const char *path[5]={
    
    "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_Jan24/pt_6to8/TMVAClassification_BDT.weights.xml",
    "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_Jan24/pt_8to10/TMVAClassification_BDT.weights.xml",
    "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_Jan24/pt_10to15/TMVAClassification_BDT.weights.xml",
    "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_Jan24/pt_15to20/TMVAClassification_BDT.weights.xml",
    "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_Jan24/pt_20to40/TMVAClassification_BDT.weights.xml"
  };
  


 for(int icent = 0; icent< N_CENTBIN; icent++){
   hcent[icent] = new TH1D(Form("hcent_%s",label_centbin[icent]), Form("hcent_%s",label_centbin[icent]), 100.0, 0.0, 100.0);

   for(int ipt = 0; ipt<PTBIN; ipt++){
     h_dca[icent][ipt] = new TH1D(Form("hdca_%s_%s", label_centbin[icent], label_pTbin[ipt]), Form("hdca_%s_%s", label_centbin[icent], label_pTbin[ipt]), bins_dca, DCA);
     h_dmass[icent][ipt] = new TH1D(Form("Dmass_%s_%s", label_centbin[icent], label_pTbin[ipt]), Form("Dmass_%s_%s", label_centbin[icent], label_pTbin[ipt]), 50, 1.9, 2.1);
     //h_phimass[icent][ipt] = new TH1D(Form("Phimass_%s_%s", label_centbin[icent], label_pTbin[ipt]), Form("Phimass_%s_%s", label_centbin[icent], label_pTbin[ipt]), 40, 1.0, 1.04);
     
     for(int ix =0; ix < numScaleFactor; ix++){
       h_dca_shift[icent][ipt][ix] = new TH1D(Form("hdca_%s_%s_%s", label_centbin[icent], label_pTbin[ipt], xconst[ix]), Form("hdca_%s_%s_%s", label_centbin[icent], label_pTbin[ipt], xconst[ix]), bins_dca, DCA);
     }
   }
 }
 
  

 TH3D *h_binning = new TH3D("centbins","",N_CENTBIN,centbinning, PTBIN,ptbinning, numScaleFactor, ScaleFactor);

 TString Str;
 ifstream fpr(Form("%s",input_file.Data()), ios::in);
 
 if(!fpr.is_open()){
   cout << "List of input files not founded!" << endl;
   return;
 }
 
 
 std::vector<TString> file_name_vector;
 string file_chain;
 while(getline(fpr, file_chain))
   {
     file_name_vector.push_back(file_chain);
   }
 
 
 TChain *tree = new TChain("Dfinder/ntLambdaCtopkpi");
 
 for (std::vector<TString>::iterator listIterator = file_name_vector.begin(); listIterator != file_name_vector.end(); listIterator++)
   {
     TFile *file = TFile::Open(*listIterator);
     
     /*if(!file || file->IsZombie())                                                     
       {                                                                                 
       cout << "File: " << *listIterator << " failed to open" << endl;                 
       continue;                                                                       
       }*/
     
     cout << "Adding file:--- " << *listIterator << "--- to the chains" << endl;
     
     tree->Add(*listIterator);
    }
 
  
 const Int_t MAX=20000;

 float D_mass = 0;
 Int_t Dsize;
 Int_t Dgen[MAX];
 
 Int_t MAXDsCandSize=50000;
 Int_t RunNo;
 Int_t LumiNo;
 Int_t CentBin;
 Float_t ephfpAngle[3];
 Float_t ephfmAngle[3];
 Float_t ephfpQ[3];
 Float_t ephfmQ[3];
 Float_t eptkAngle[2];
 Float_t eptkQ[2];
 Float_t Dpt[MAXDsCandSize];
 Float_t Dphi[MAXDsCandSize];
 
 Float_t Dmass[MAXDsCandSize];
 Float_t Dy[MAXDsCandSize];
 Float_t Ddca[MAXDsCandSize];
 
 Float_t Dalpha[MAXDsCandSize];
 Float_t DsvpvDistance[MAXDsCandSize];
 Float_t DsvpvDisErr[MAXDsCandSize];
 Float_t Dchi2cl[MAXDsCandSize];
 Float_t Dtrk1Pt[MAXDsCandSize];
 Float_t Dtrk2Pt[MAXDsCandSize];
 Float_t Dtrk3Pt[MAXDsCandSize];
 Float_t Dtrk1Eta[MAXDsCandSize];
 Float_t Dtrk2Eta[MAXDsCandSize];
 Float_t Dtrk3Eta[MAXDsCandSize];
 Float_t ImpactParameter3D[MAXDsCandSize];
 Float_t ImpactParameter3Derror[MAXDsCandSize];
 Float_t Dchi2ndf[MAXDsCandSize];
 
 tree->SetBranchAddress("Dsize", &Dsize);
 tree->SetBranchAddress("CentBin", &CentBin);
 tree->SetBranchAddress("Dgen", &Dgen);
 tree->SetBranchAddress("ephfpAngle", &ephfpAngle);
 tree->SetBranchAddress("ephfmAngle", &ephfmAngle);
 tree->SetBranchAddress("ephfpQ", &ephfpQ);
 tree->SetBranchAddress("ephfmQ", &ephfmQ);
 tree->SetBranchAddress("eptkAngle", &eptkAngle);
 tree->SetBranchAddress("eptkQ", &eptkQ);
 tree->SetBranchAddress("Dpt", &Dpt);
 tree->SetBranchAddress("Dphi", &Dphi);
 tree->SetBranchAddress("Dmass", &Dmass);
 tree->SetBranchAddress("Dy", &Dy);
 tree->SetBranchAddress("RunNo", &RunNo);
  tree->SetBranchAddress("Ddca", &Ddca);
 tree->SetBranchAddress("Dchi2ndf", &Dchi2ndf);
 tree->SetBranchAddress("Dalpha", &Dalpha);
 tree->SetBranchAddress("DsvpvDistance", &DsvpvDistance);
 tree->SetBranchAddress("DsvpvDisErr", &DsvpvDisErr);
 tree->SetBranchAddress("Dchi2cl", &Dchi2cl);
 tree->SetBranchAddress("Dtrk1Pt", &Dtrk1Pt);
 tree->SetBranchAddress("Dtrk2Pt", &Dtrk2Pt);
 tree->SetBranchAddress("Dtrk3Pt", &Dtrk3Pt);
 
 tree->SetBranchAddress("Dtrk1Eta", &Dtrk1Eta);
 tree->SetBranchAddress("Dtrk2Eta", &Dtrk2Eta);
 tree->SetBranchAddress("Dtrk3Eta", &Dtrk3Eta);
  
 tree->SetBranchStatus("*", 0);
 for (const auto& p : {"Dsize", "CentBin","Dgen" , "ephfpAngle", "ephfmAngle", "ephfpQ", "ephfmQ", "eptkAngle", "eptkQ", "Dpt", "Dphi", "Dmass", "Dy","RunNo","Ddca","Dchi2ndf" ,"Dalpha", "DsvpvDistance", "DsvpvDisErr", "Dchi2cl", "Dtrk1Pt", "Dtrk2Pt" , "Dtrk3Pt" ,"Dtrk1Eta", "Dtrk2Eta", "Dtrk3Eta"})
   tree->SetBranchStatus(p, 1);
 
 
 //You need to define exactly same variables as used in BDT training                                                       
 Float_t dlengthsign_,dchi2cl_,dautrk1Pt_,dautrk2Pt_,dautrk3Pt_,dalpha_,dautrkratio_,dautrksumratio_,dautrksum_,dpt_,dautrk1ratio_,dautrk2ratio_,dautrk3ratio_,cosdalpha_,trakrat_,dca ;
 
 TMVA::Reader *reader[N_CENTBIN][PTBIN];
 
 for(int icent =0; icent< N_CENTBIN; icent++){
   for(int ipt = 0; ipt<PTBIN; ipt++){
     reader[icent][ipt] = new TMVA::Reader( "!Color:!Silent" );
   }
 }
 
 for(int icent =0; icent< N_CENTBIN; icent++){
   for(int ipt = 0; ipt<PTBIN; ipt++){
     
     if(ipt ==0 || ipt ==1 || ipt == 2 ){
       reader[icent][ipt]->AddVariable("TMath::Log10(dlengthsign)", &dlengthsign_);
       reader[icent][ipt]->AddVariable("dchi2cl", &dchi2cl_);
       reader[icent][ipt]->AddVariable("dalpha", &dalpha_);
       reader[icent][ipt]->AddVariable("dautrk1Pt/dpt", &dautrk1Pt_);
       reader[icent][ipt]->AddVariable("dautrk2Pt/dpt", &dautrk2Pt_);
       reader[icent][ipt]->AddVariable("TMath::Abs(dautrk1Pt + dautrk2Pt + dautrk3Pt)/dpt", &dautrksumratio_);
       //reader[icent][ipt]->AddVariable("dautrk1Pt/dautrk2Pt+dautrk1Pt/dautrk3Pt+dautrk2Pt/dautrk3Pt", &trakrat_);
       reader[icent][ipt]->BookMVA(Form("BDT_%d%d", icent, ipt), path[ipt]);
     }
     if(ipt == 3){
       reader[icent][ipt]->AddVariable("TMath::Log10(dlengthsign)", &dlengthsign_);
       reader[icent][ipt]->AddVariable("dchi2cl", &dchi2cl_);
       reader[icent][ipt]->AddVariable("dalpha", &dalpha_);
       reader[icent][ipt]->AddVariable("dautrk1Pt/dpt", &dautrk1Pt_);
       reader[icent][ipt]->AddVariable("dautrk2Pt/dpt", &dautrk2Pt_);
       reader[icent][ipt]->AddVariable("dautrk1Pt/dautrk2Pt+dautrk1Pt/dautrk3Pt+dautrk2Pt/dautrk3Pt", &trakrat_);
       reader[icent][ipt]->BookMVA(Form("BDT_%d%d", icent, ipt), path[ipt]);
     }
     
     if( ipt == 4 ){
       reader[icent][ipt]->AddVariable("TMath::Log10(dlengthsign)", &dlengthsign_);
       reader[icent][ipt]->AddVariable("dchi2cl", &dchi2cl_);
       reader[icent][ipt]->AddVariable("dalpha", &dalpha_);
       reader[icent][ipt]->AddVariable("dautrk1Pt/dpt", &dautrk1Pt_);
       reader[icent][ipt]->AddVariable("dautrk2Pt/dpt", &dautrk2Pt_);
       reader[icent][ipt]->AddVariable("TMath::Abs(dautrk1Pt + dautrk2Pt + dautrk3Pt)/dpt", &dautrksumratio_);
       //reader[icent][ipt]->AddVariable("dautrk1Pt/dautrk2Pt+dautrk1Pt/dautrk3Pt+dautrk2Pt/dautrk3Pt", &trakrat_);
       reader[icent][ipt]->BookMVA(Form("BDT_%d%d", icent, ipt), path[ipt]);
     }
     
   }
 }
 
 Int_t nevent =tree->GetEntries();
 
 for (int ievt =0; ievt <nevent ; ievt++){
   
   tree->GetEntry(ievt);

   //CentBin = 0-100 saved in Ntuples!
   //if(CentBin < centmin  || CentBin > centmax) continue;
   
   //if(ievt % 10000 == 0)
   //printf("current entry = %d out of %d : %.3f %%\n", ievt, nevent, (Double_t)ievt / nevent * 100);
   
   if (CentBin >= max_centbin[N_CENTBIN-1] || CentBin < min_centbin[N_CENTBIN-1]) continue;
   
   Int_t i_centbin = (h_binning->GetXaxis()->FindBin(CentBin))-1;
   
   hcent[i_centbin]->Fill(CentBin);
   
   int np = Dsize;
   
   for (int j =0; j < np; j++){

     if (Dpt[j] < 6.0 || Dpt[j] >= 40.0) continue;
     
     if (Dgen[j] != 23344) continue;
     //if (TMath::Abs(Dy[j]) > 2.4) continue;
     if (fabs(Dy[j]) > 1.0) continue;
     if (fabs(Dtrk1Eta[j]) > 1.2) continue;
     if(fabs(Dtrk2Eta[j]) > 1.2) continue;
     if (fabs(Dtrk3Eta[j]) > 1.2) continue;
     if (Dalpha[j] > 0.356) continue;
     //if (Dalpha[i] > 0.12) continue;
     if (Dchi2cl[j] < 0.14) continue;
     //if (DsvpvDistance[j]/DsvpvDisErr[j] < 2.5 ) continue;

     if ((TMath::Log10(DsvpvDistance[j] / DsvpvDisErr[j])) < 0.503) continue;

     Int_t i_pTbin = (h_binning->GetYaxis()->FindBin(Dpt[j]))-1;
     
     if (i_pTbin == 0) {
       dlengthsign_ = TMath::Log10(DsvpvDistance[j] / DsvpvDisErr[j]);  // 1s
       dchi2cl_ = Dchi2cl[j];  // 2
       dalpha_ = Dalpha[j];  // 3r
       dautrk1Pt_ = Dtrk1Pt[j] / Dpt[j];  // 4th
       dautrk2Pt_ = Dtrk2Pt[j] / Dpt[j];  // 5th
       dautrksumratio_ = TMath::Abs(Dtrk1Pt[j] + Dtrk2Pt[j] + Dtrk3Pt[j]) / Dpt[j]; // 6th
       
     }
     
     if (i_pTbin == 1) {
       dlengthsign_ = TMath::Log10(DsvpvDistance[j] / DsvpvDisErr[j]);  // 1st
       dchi2cl_ = Dchi2cl[j];  // 2nd
       dalpha_ = Dalpha[j];  // 3rd
       dautrk1Pt_ = Dtrk1Pt[j] / Dpt[j];  // 4t
       dautrk2Pt_ = Dtrk2Pt[j] / Dpt[j];  // 5t
       dautrksumratio_ = TMath::Abs(Dtrk1Pt[j] + Dtrk2Pt[j] + Dtrk3Pt[j]) / Dpt[j]; // 6th
     }
     
     if (i_pTbin == 2) {
       dlengthsign_ = TMath::Log10(DsvpvDistance[j] / DsvpvDisErr[j]);  // 1st
       dchi2cl_ = Dchi2cl[j];  // 2
       dalpha_ = Dalpha[j];  // 3r
       dautrk1Pt_ = Dtrk1Pt[j] / Dpt[j];  // 4t
       dautrk2Pt_ = Dtrk2Pt[j] / Dpt[j];  // 5
       dautrksumratio_ = TMath::Abs(Dtrk1Pt[j] + Dtrk2Pt[j] + Dtrk3Pt[j]) / Dpt[j]; // 6th
     }
     
     
     if (i_pTbin == 3) {
       dlengthsign_ = TMath::Log10(DsvpvDistance[j] / DsvpvDisErr[j]);  // 1st
       dchi2cl_ = Dchi2cl[j];  // 2nd
       dalpha_ = Dalpha[j];  // 3rd
       dautrk1Pt_ = Dtrk1Pt[j] / Dpt[j];  // 4th
       dautrk2Pt_ = Dtrk2Pt[j] / Dpt[j];  // 5th
       dautrksumratio_ = TMath::Abs(Dtrk1Pt[j] + Dtrk2Pt[j] + Dtrk3Pt[j]) / Dpt[j]; // 6th
     }
     
     if (i_pTbin == 4) {
       dlengthsign_ = TMath::Log10(DsvpvDistance[j] / DsvpvDisErr[j]);  // 1st
       dchi2cl_ = Dchi2cl[j];  // 2nd
       dalpha_ = Dalpha[j];  // 3rd
       dautrk1Pt_ = Dtrk1Pt[j] / Dpt[j];  // 4th
       dautrk2Pt_ = Dtrk2Pt[j] / Dpt[j];  // 5th
       dautrksumratio_ = TMath::Abs(Dtrk1Pt[j] + Dtrk2Pt[j] + Dtrk3Pt[j]) / Dpt[j]; // 6th
     }
     
     //Int_t i_SFbin = (h_binning->GetZaxis()->FindBin(Ddca[i]))-1;
     /*
     for (int ipt = 0; ipt < PTBIN; ipt++) {
       if (!reader[0][ipt]) {
	 cerr << "ERROR: reader[0][" << ipt << "] is nullptr!" << endl;
	 return;
       }
     }
     
     if (i_centbin < 0 || i_centbin >= N_CENTBIN) {
       cerr << "Invalid i_centbin = " << i_centbin << endl;
       continue;
     }
     if (i_pTbin < 0 || i_pTbin >= PTBIN) {
       cerr << "Invalid i_pTbin = " << i_pTbin << " for pT = " << Dpt[j] << endl;
       continue;
     }
     
     cout<<"pt bin :"<<Dpt[j]<<" centrality : "<<CentBin<<endl;
     */
     mvaFi = reader[i_centbin][i_pTbin]->EvaluateMVA( Form("BDT_%d%d", i_centbin, i_pTbin) );
     if(mvaFi <= GetBDTCut(Dpt[j],CentBin)) continue;
    
     
     //for(int ipt =0; ipt<PTBIN; ipt++){
     //if (Dpt[j]>ptmin[ipt] && Dpt[j]<ptmax[ipt]){
     h_dmass[i_centbin][i_pTbin]->Fill(Dmass[j]);
     //h_phimass[i_centbin][i_pTbin]->Fill(DtktkResmass[j]);
     h_dca[i_centbin][i_pTbin]->Fill(Ddca[j]);
     
     for(int i = 0; i< numScaleFactor; i++){
       //h_dca_shift[i_centbin][i_pTbin][i]->Fill(Ddca[j]);
       //h_dca_shift[i_centbin][i_pTbin][i]->Scale(ScaleFactor[i]);
       h_dca_shift[i_centbin][i_pTbin][i]->Fill(Ddca[j]*ScaleFactor[i]);
     }
     //}
     //}

   }//--particle loop
   
 }//--Evt loop
 
 delete tree;
 
 for(int icent=0; icent<N_CENTBIN; icent++){
   for(int ipt = 0; ipt<PTBIN; ipt++){
     delete reader[icent][ipt];
   }
 }
 
 fout->cd();
 
 for(int icent =0; icent< N_CENTBIN; icent++){
   hcent[icent]->Write();
   for(int ipt =0; ipt<PTBIN; ipt++){
     h_dmass[icent][ipt]->Write();
     //h_phimass[icent][ipt]->Write();
     h_dca[icent][ipt]->Write();
     
     for(int i=0; i<numScaleFactor; i++){
       h_dca_shift[icent][ipt][i]->Write();
     }
   }
 }
 auto stop = high_resolution_clock::now();
 auto duration = duration_cast<minutes>(stop - start);
 
 cout << "Total time taken: "<< duration.count() << "minutes" << endl;
 
 //fout->Write();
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

      MC_DCA(inputfile, itxtout, outfile);
    }
  return 0;
}
