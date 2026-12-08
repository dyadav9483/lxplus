#include <iostream>
#include <cstdlib>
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
#include "TH2.h"
#include "TH3.h"
#include "TMath.h"
#include "TComplex.h"
#include <TVector3.h>

#include "TMVA/Tools.h"
#include "TMVA/Reader.h"

using namespace std;
using namespace TMVA;
using namespace std::chrono;


Double_t GetBDTCut(Double_t pt, Int_t CentBin) {
  Double_t bdtcut = -1.;
  const int PTBIN = 5;

  //for S/S_error                                                                                           
  Double_t bdtcut_30_50[PTBIN] = {0.4755,0.03895,-0.81,-0.30,-0.05502};
    
  Double_t ptBDTbin[PTBIN+1] = {6.0, 8.0, 10.0, 15.0, 20.0, 40.0};
  if (CentBin >= 30 && CentBin < 50) {
    for (int i=0; i<PTBIN; i++)  if (ptBDTbin[i]<pt && ptBDTbin[i+1]>pt) bdtcut = bdtcut_30_50[i];
  }

  return bdtcut;
}


void Data_DCA(TString input_file, int itxtoutFile, TString out_file){

  //******* Change accordingly ******* 
  const char* date = "Jan24";
  std::string outfilename = Form("%s/Hist_DATA_MB0to19_withoutDCA_%s_%d" , out_file.Data(), date, itxtoutFile);
  //**********************************

  const int N_CENTBIN = 1;
  Int_t min_centbin[N_CENTBIN]={30};
  Int_t max_centbin[N_CENTBIN]={50};
  Double_t centbinning[N_CENTBIN+1]={30, 50};
  const char* label_centbin[N_CENTBIN]={"cent30to50"};
  const char* centbin[N_CENTBIN]={"30 <= cent < 50 %"};

  /*const int N_CENTBIN = 1;
  Int_t min_centbin[N_CENTBIN]={30};
  Int_t max_centbin[N_CENTBIN]={50};
  Double_t centbinning[N_CENTBIN+1]={30, 50};
  const char* label_centbin[N_CENTBIN]={"cent30to50"};
  const char* centbin[N_CENTBIN]={"30 <= cent < 50 %"};*/
  

  const int N_PTBIN = 5;
  Float_t min_pTbin[N_PTBIN]={6.0,8.0,10.0,15.0, 20.0};
  Float_t max_pTbin[N_PTBIN]={8.0,10.0,15.0,20.0, 40.0};
  Double_t ptbinning[N_PTBIN+1]={ 6.0, 8.0, 10.0, 15.0, 20.0, 40.0};
  const char* label_pTbin[N_PTBIN]={"pT6to8","pT8to10","pT10to15","pT15to20", "pT20to40"};
  TString pTbin[N_PTBIN]={"6.0 < pT < 8.0","8.0 < pT < 10.0 GeV","10.0 < pT < 15.0 GeV","15.0 < pT < 20.0 GeV", "20.0 < pT < 40.0"};

  const int N_DCABIN = 1;
  Float_t min_Dcabin[N_DCABIN]={0.0};
  Float_t max_Dcabin[N_DCABIN]={50.0};
  TString label_Dcabin[N_DCABIN]={"0to50"};
  TString Dcabin[N_DCABIN]={"0 < dcaSig < 50.0"};
  Double_t dcabinning[N_DCABIN+1]={0.0, 50.0};


  //const Int_t nbin =31;
  
  //const Int_t dca_bins =11;  

  //Double_t  DCA[dca_bins+1]={0.0, 0.002, 0.004, 0.006, 0.008, 0.01, 0.012, 0.016, 0.022, 0.03, 0.05, 0.12};

  //Double_t  DCA[dca_bins+1]={0.0, 0.002, 0.004, 0.006, 0.008, 0.01, 0.012, 0.016, 0.022, 0.03, 0.05, 0.12};
  //const char*label_dca[dca_bins]={"dca_0to0p002", "dca_0p002to0p004", "dca_0p004to0p006", "dca_0p006to0p008", "dca_0p008to0p01", "dca_0p01to0p012", "dca_0p012to0p016", "dca_0p016to0p022", "dca_0p022to0p03", "dca_0p03to0p05","dca_0p05to0p12"};

  //New bin (ARC suggestion)
  //const Int_t dca_bins = 7;  
  //Double_t  DCA[dca_bins+1]={0.0, 0.003, 0.006, 0.009, 0.012, 0.016, 0.03, 0.12};
  //const char*label_dca[dca_bins]={"dca_0to0p003", "dca_0p003to0p006", "dca_0p006to0p009", "dca_0p009to0p012", "dca_0p012to0p016", "dca_0p016to0p03", "dca_0p03to0p12"};

  //New bin (v2)
  const Int_t dca_bins = 5;  
  Double_t  DCA[dca_bins+1]={0.0, 0.004, 0.008, 0.012, 0.02, 0.12};
  const char*label_dca[dca_bins]={"dca_0to0p004", "dca_0p004to0p008", "dca_0p008to0p012", "dca_0p012to0p02", "dca_0p02to0p12"};
  

  
  Double_t mvaFi=0.0;

  TH1F* hcent[N_CENTBIN];
  TH1F * h_DCA[N_CENTBIN][N_PTBIN];
  TH1F * h_dmass[N_CENTBIN][N_PTBIN][dca_bins];
  //TH1F * h_phimass[N_CENTBIN][dca_bins];


  const char *path[5]={
    "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_files/oldpt/pT6to8/TMVAClassification_BDT.weights.xml",
    "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_files/oldpt/pT8to10/TMVAClassification_BDT.weights.xml",
    "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_files/oldpt/pT10to15/TMVAClassification_BDT.weights.xml",
    "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_files/newpt/new_BDt/pt15to25/TMVAClassification_BDT.weights.xml",
    "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_files/newpt/new_BDt/pt25to50/TMVAClassification_BDT.weights.xml"
  };
  
  //Float_t dmass[nbin];

  //Define all histograms
  for(int icent = 0; icent< N_CENTBIN; icent++){
    hcent[icent] = new TH1F(Form("hcent_%s",label_centbin[icent]), Form("hcent_%s",label_centbin[icent]), 100.0, 0.0, 100.0);
    for(int ipt=0; ipt<N_PTBIN; ipt++){    
      h_DCA[icent][ipt]=new TH1F(Form("DCA_%s_%s", label_centbin[icent], label_pTbin[ipt]), Form("DCA_%s_%s", label_centbin[icent], label_pTbin[ipt]), dca_bins, DCA);
      
      for (int n=0; n<dca_bins; n++){
	h_dmass[icent][ipt][n]=new TH1F(Form("dmass_%s_%s_%s",label_centbin[icent], label_pTbin[ipt], label_dca[n]), Form("dmass_%s_%s_%s",label_centbin[icent], label_pTbin[ipt], label_dca[n]), 80, 2.1, 2.5);
      }
    }
  }


  TH3D *h_binning = new TH3D("centbins","",N_CENTBIN,centbinning, N_PTBIN,ptbinning, dca_bins, DCA);

  
  TString Str;
  ifstream fpr(Form("%s",input_file.Data()), ios::in);

  if(!fpr.is_open()){
    cout << "List of input files not found!" << endl;
    return;
  }

  auto start = high_resolution_clock::now();


  std::vector<TString> file_name_vector;
  string file_chain;
  while(getline(fpr, file_chain))
    {
      file_name_vector.push_back(file_chain);
    }
  //fpr.close();
  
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
  
  //if (!file || file -> IsZombie() || file->TestBit(TFile::kRecovered)) {delete file; continue;}
  
  
  const Int_t MAX=20000;
  
  float D_mass = 0;
  Int_t centrality;
  Int_t Dsize;
   
  Float_t ephfpAngle[3];
  Float_t ephfmAngle[3];
  Float_t ephfpQ[3];
  Float_t ephfmQ[3];
  Float_t eptkAngle[2];
  Float_t eptkQ[2];
  Float_t Deta[MAX];
  Float_t Dpt[MAX];
  Float_t Dy[MAX];
  Float_t flavor[MAX];
  Float_t Dmass[MAX];
  Float_t Ddca[MAX];

  Float_t Dalpha[MAX];
  Float_t DsvpvDistance[MAX];
  Float_t DsvpvDisErr[MAX];
  Float_t Dchi2cl[MAX];
  Float_t Dtrk1Pt[MAX];
  Float_t Dtrk2Pt[MAX];
  Float_t Dtrk3Pt[MAX];
  Float_t Dtrk1Eta[MAX];
  Float_t Dtrk2Eta[MAX];
  Float_t Dtrk3Eta[MAX];

  tree->SetBranchAddress("Dsize", &Dsize);
  tree->SetBranchAddress("centrality", &centrality);
  tree->SetBranchAddress("ephfpAngle", &ephfpAngle);
  tree->SetBranchAddress("ephfmAngle", &ephfmAngle);
  tree->SetBranchAddress("ephfpQ", &ephfpQ);
  tree->SetBranchAddress("ephfmQ", &ephfmQ);
  tree->SetBranchAddress("eptkAngle", &eptkAngle);
  tree->SetBranchAddress("eptkQ", &eptkQ);
  tree->SetBranchAddress("Dpt", &Dpt);
  tree->SetBranchAddress("Dpt", &Dpt);
  tree->SetBranchAddress("Dmass", &Dmass);
  tree->SetBranchAddress("Dy", &Dy);
  //tree->SetBranchAddress("Ddca", &Ddca);
  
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
  for (const auto& p : {"Dsize", "centrality", "ephfpAngle", "ephfmAngle", "ephfpQ", "ephfmQ", "eptkAngle", "eptkQ", "Dpt", "Dmass", "Dy", "Dalpha" ,"DsvpvDistance", "DsvpvDisErr", "Dchi2cl", "Dtrk1Pt", "Dtrk2Pt" , "Dtrk3Pt","Dtrk1Eta", "Dtrk2Eta", "Dtrk3Eta"})
    tree->SetBranchStatus(p, 1);
  
  //You need to define exactly same variables as used in BDT training      
  Float_t dlengthsign_,dchi2cl_,dautrk1Pt_,dautrk2Pt_,dautrk3Pt_,dalpha_,dautrkratio_,dautrksumratio_,dautrksum_,dpt_ ;
  Float_t TMath_Max_TMath_Max_dautrk1Pt_dautrk2Pt__dautrk3Pt__D_TMath_Min_TMath_Min_dautrk1Pt_dautrk2Pt__dautrk3Pt_;
  
  Float_t _dautrk1Pt_P_dautrk2Pt_P_dautrk3Pt__D_dlengthsign_;
  Float_t TMath_Log_dlengthsign_;
  Float_t TMath_Log_dlengthsign_D_dmass_;
  Float_t dalpha_T__dautrk1Pt_P_dautrk2Pt_P_dautrk3Pt_;
  Float_t trakrat_;
  
  
  TMVA::Reader *reader[N_CENTBIN][N_PTBIN];

  for(int icent =0; icent< N_CENTBIN; icent++){
    for(int ipt = 0; ipt<N_PTBIN; ipt++){
      reader[icent][ipt] = new TMVA::Reader( "!Color:!Silent" );
    }
  }

  for(int icent =0; icent< N_CENTBIN; icent++){
    for(int ipt = 0; ipt<N_PTBIN; ipt++){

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
        if(ipt == 3 || ipt == 4 ){

          reader[icent][ipt]->AddVariable("TMath::Log10(dlengthsign)", &dlengthsign_);
          reader[icent][ipt]->AddVariable("dchi2cl", &dchi2cl_);
          reader[icent][ipt]->AddVariable("dalpha", &dalpha_);
          reader[icent][ipt]->AddVariable("dautrk1Pt/dpt", &dautrk1Pt_);
          reader[icent][ipt]->AddVariable("dautrk2Pt/dpt", &dautrk2Pt_);
          reader[icent][ipt]->AddVariable("dautrk1Pt/dautrk2Pt+dautrk1Pt/dautrk3Pt+dautrk2Pt/dautrk3Pt", &trakrat_);

          reader[icent][ipt]->BookMVA(Form("BDT_%d%d", icent, ipt), path[ipt]);
       }
      
    }
  }
  
  Int_t nevent =tree->GetEntries();
  std::cout<<"nevent="<<nevent<<std::endl;
  
  for (int ievt =0; ievt < nevent; ievt++)
    {
      tree->GetEntry(ievt);
      
      //centrality is set to 0-100 in Ntuples!
      //if (centrality < centmin || centrality > centmax) continue;
      if (centrality< min_centbin[0] || centrality >= max_centbin[N_CENTBIN-1]) continue;
      Int_t i_centbin = (h_binning->GetXaxis()->FindBin(centrality))-1;
      
      hcent[i_centbin]->Fill(centrality);    

      int np = Dsize;
      //std::cout<<"Dsize="<<np<<std::endl;
      
      for (int j =0; j < np; j++)
	{
	  
	  if (fabs(Dy[j]) > 1.0)continue;
	  if (fabs(Dtrk1Eta[j]) > 1.2)continue;
	  if (fabs(Dtrk2Eta[j]) > 1.2)continue;
	  if (fabs(Dtrk3Eta[j]) > 1.2)continue;
	  if (Dalpha[j] > 0.356) continue;
	  
	  if (Dchi2cl[j] < 0.14) continue;
	  
	  //if (DsvpvDistance[j]/DsvpvDisErr[j] < 2.5 ) continue
	  
	  
	  if (TMath::Log10(DsvpvDistance[j] / DsvpvDisErr[j]) < 0.483) continue;
	  
	  if (Dpt[j] > max_pTbin[PTBIN-1] || Dpt[j] < min_pTbin[0]) continue;	  
	  
	  Int_t i_pTbin = (h_binning->GetYaxis()->FindBin(Dpt[j]))-1;
	  Int_t i_dcabin = (h_binning->GetZaxis()->FindBin(Ddca[j]))-1;

	  if (i_pTbin == 0) {
          dlengthsign_ = TMath::Log10(DsvpvDistance[j] / DsvpvDisErr[j]);  // 1st
          dchi2cl_ = Dchi2cl[j];  // 2nd
          dalpha_ = Dalpha[j];  // 3rd
          dautrk1Pt_ = Dtrk1Pt[j] / Dpt[j];  // 4th
          dautrk2Pt_ = Dtrk2Pt[j] / Dpt[j];  // 5th
          dautrksumratio_ = TMath::Abs(Dtrk1Pt[j] + Dtrk2Pt[j] + Dtrk3Pt[j]) / Dpt[j]; // 6t

        }

        if (i_pTbin == 1) {
          dlengthsign_ = TMath::Log10(DsvpvDistance[j] / DsvpvDisErr[j]);  // 1
          dchi2cl_ = Dchi2cl[j];  // 2n
          dalpha_ = Dalpha[j];  // 3rd
          dautrk1Pt_ = Dtrk1Pt[j] / Dpt[j];  // 4th
          dautrk2Pt_ = Dtrk2Pt[j] / Dpt[j];  // 5t
          dautrksumratio_ = TMath::Abs(Dtrk1Pt[j] + Dtrk2Pt[j] + Dtrk3Pt[j]) / Dpt[j]; // 6th
	  

        }

        if (i_pTbin == 2) {
          dlengthsign_ = TMath::Log10(DsvpvDistance[j] / DsvpvDisErr[j]);  // 1st
          dchi2cl_ = Dchi2cl[j];  // 2nd
          dalpha_ = Dalpha[j];  // 3rd
          dautrk1Pt_ = Dtrk1Pt[j] / Dpt[j];  // 4th
          dautrk2Pt_ = Dtrk2Pt[j] / Dpt[j];  // 5th
          dautrksumratio_ = TMath::Abs(Dtrk1Pt[j] + Dtrk2Pt[j] + Dtrk3Pt[j]) / Dpt[j]; // 6th
	  

        }

        if (i_pTbin == 3) {
          dlengthsign_ = TMath::Log10(DsvpvDistance[j] / DsvpvDisErr[j]);  // 1s
          dchi2cl_ = Dchi2cl[j];  // 2
          dalpha_ = Dalpha[j];  // 3rd
          dautrk1Pt_ = Dtrk1Pt[j] / Dpt[j];  // 4t
          dautrk2Pt_ = Dtrk2Pt[j] / Dpt[j];  // 5th
          trakrat_ = Dtrk1Pt[j]/Dtrk2Pt[j] + Dtrk1Pt[j]/Dtrk3Pt[j] + Dtrk2Pt[j]/Dtrk3Pt[j];
        }

        if (i_pTbin == 4) {
          dlengthsign_ = TMath::Log10(DsvpvDistance[j] / DsvpvDisErr[j]);  // 1st
          dchi2cl_ = Dchi2cl[j];  // 2nd
          dalpha_ = Dalpha[j];  // 3
          dautrk1Pt_ = Dtrk1Pt[j] / Dpt[j];  // 4th
          dautrk2Pt_ = Dtrk2Pt[j] / Dpt[j];  // 5th
          trakrat_ = Dtrk1Pt[j]/Dtrk2Pt[j] + Dtrk1Pt[j]/Dtrk3Pt[j] + Dtrk2Pt[j]/Dtrk3Pt[j];
          }
	  
	  mvaFi = reader[i_centbin][i_pTbin]->EvaluateMVA( Form("BDT_%d%d",i_centbin, i_pTbin) );
	  if(mvaFi <= GetBDTCut(Dpt[j],centrality)) continue;

	  h_DCA[i_centbin][i_pTbin]->Fill(Ddca[j]);
	  
	  h_dmass[i_centbin][i_pTbin][i_dcabin]->Fill(Dmass[j]);


	  
	  
	  //}
	  
	  //}//---ipT loop
	  
	}//---particle loop--
      
    }//---event loop---
  
  delete tree;
  
  for(int icent=0; icent<N_CENTBIN; icent++){
    for(int ipt = 0; ipt<N_PTBIN; ipt++){
      delete reader[icent][ipt];
    }
  }


  
  TFile* fout = new TFile(Form("%s.root", outfilename.c_str()), "recreate");
  fout->cd();
  for(int icent =0; icent< N_CENTBIN; icent++){
    hcent[icent]->Write();
  }
  fout->cd();
  for(int icent =0; icent< N_CENTBIN; icent++){
    for(int i_pt=0; i_pt<N_PTBIN; i_pt++){
      fout->mkdir(Form("out_DCA_%s_%s",label_centbin[icent], label_pTbin[i_pt]));
      fout->cd(Form("out_DCA_%s_%s",label_centbin[icent], label_pTbin[i_pt]));
      h_DCA[icent][i_pt]->Write();
      
      for(int idca=0; idca<dca_bins; idca++){
	h_dmass[icent][i_pt][idca]->Write();  
      }
    }
  }
  
  
  auto stop = high_resolution_clock::now();
  auto duration = duration_cast<minutes>(stop - start);
  
  cout << "Total time taken: "<< duration.count() << "minutes" << endl;

  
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

      Data_DCA(inputfile, itxtout, outfile);
    }
  return 0;
}

