#include<iostream>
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

#include "TMVA/Tools.h"
#include "TMVA/Reader.h"
  
using namespace std::chrono;
using namespace std;
using namespace TMVA;

const int CENTBIN =1;
const char* label_cent[CENTBIN]={"cent60100"};
Int_t min_cent[CENTBIN]= {60};
Int_t max_cent[CENTBIN]= {100};
Double_t centbinning[CENTBIN+1]= {60, 100};

/*
const int N_PTBIN = 1;  
const char* label_pTbin[N_PTBIN]={"pT1012p5"};
TString pTbin[N_PTBIN]={ "10.0 < pT < 12.5 GeV"};
Float_t min_pTbin[N_PTBIN]={10.0};
Float_t max_pTbin[N_PTBIN]={12.5};
Double_t ptbinning[N_PTBIN+1]={10.0, 12.5};
*/
const int N_PTBIN = 1;
const char* label_pTbin[N_PTBIN]={"pT10to12p5"};
TString pTbin[N_PTBIN]={ "10 < pT < 12.5 GeV"};
Float_t min_pTbin[N_PTBIN]={10.0};
Float_t max_pTbin[N_PTBIN]={12.5};
Double_t ptbinning[N_PTBIN+1]={10.0, 12.5};
/*
const Int_t nbin =60;
Double_t BDT_cuts[nbin+1]= {-0.3,-0.38,-0.37,-0.36,-0.35,-0.34,-0.33,-0.32,-0.31,-0.30, -0.29, -0.28, -0.27, -0.26, -0.25, -0.24, -0.23, -0.22, -0.21, -0.20, -0.19,-0.18, -0.17, -0.16,-0.15, -0.14, -0.13, -0.12, -0.11, -0.1, -0.09, -0.08, -0.07, -0.06, -0.05, -0.04, -0.03, -0.02, -0.01, 0.0, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.10, 0.11, 0.12, 0.13, 0.14, 0.15, 0.16, 0.17, 0.18, 0.19, 0.20, 0.21, 0.22, 0.23, 0.24, 0.25, 0.26, 0.27, 0.28, 0.29, 0.30};

const char* bdt[nbin+1]= {"n0p30","n0p29","n0p28","n0p27","n0p26","n0p25","n0p24","n0p23","n0p22","n0p21","n0p20","n0p19","n0p18","n0p17","n0p16", "n0p15", "n0p14", "n0p13", "n0p12", "n0p11", "n0p1", "n0p09", "n0p08", "n0p07" ,"n0p06" , "n0p05","n0p04","n0p03","n0p02","n0p01", "0p0", "0p1",  "0p02","0p03", "0p04","0p05", "0p06","0p07", "0p08", "0p09", "0p10", "0p11", "0p12","0p13", "0p14", "0p15", "0p16", "0p17",  "0p18","0p19",  "0p20", "0p21", "0p22", "0p23", "0p24", "0p25",  "0p26", "0p27", "0p28", "0p29", "0p30"};
*/
const Int_t nbin =59;
Double_t BDT_cuts[nbin+1]= { 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.10, 0.11, 0.12, 0.13, 0.14, 0.15, 0.16, 0.17, 0.18, 0.19, 0.20, 0.21, 0.22, 0.23, 0.24, 0.25, 0.26, 0.27, 0.28, 0.29, 0.30, 0.31, 0.32, 0.33,0.34,0.35,0.36,0.37,0.38,0.39,0.40,0.41,0.42,0.43,0.44,0.45,0.46,0.47,0.48,0.49,0.50,0.51,0.52,0.53,0.54,0.55,0.56,0.57,0.58,0.59,0.60};

const char* bdt[nbin+1]= { "0p01",  "0p02","0p03", "0p04","0p05", "0p06","0p07", "0p08", "0p09", "0p10", "0p11", "0p12","0p13", "0p14", "0p15", "0p16", "0p17",  "0p18","0p19",  "0p20", "0p21", "0p22", "0p23", "0p24", "0p25",  "0p26", "0p27", "0p28", "0p29", "0p30","0p31","0p32","0p33","0p34","0p35","0p36","0p37","0p38","0p39","0p40","0p41","0p42","0p43","0p44","0p45","0p46","0p47","0p48","0p49","0p50","0p51","0p52","0p53","0p54","0p55","0p56","0p57","0p58","0p59","0p60",};

void BDT_scan_final_forLc(TString input_file, int itxtoutFile, TString out_file){

  TH1::StatOverflows(kTRUE);
  TH2::StatOverflows(kTRUE);
  TH3::StatOverflows(kTRUE);
  TH1::SetDefaultSumw2(); //Added newly                                                                                                     
  TH2::SetDefaultSumw2(); //Added newly
  TH3::SetDefaultSumw2(); //Added newly
  
  const char* date = "Nov8";
  std::string outfilename = Form("%s/Data_BDTscan_allcent3550_%s_%d",out_file.Data(), date, itxtoutFile);

  TFile* fout = new TFile(Form("%s.root", outfilename.c_str()), "recreate");

  //const char* path[CENTBIN][7];

  //for(int icent=0; icent<CENTBIN; icent++){
  /*const char*path[6]={
      "/afs/cern.ch/work/n/nsaha/tmva/TMVA_HFgroup/tutorialTMVABntupleRunII_46/myTMVA/weights/TMVA_BDT_PbPb_pt_4p0_6p0.weights.xml",
      "/afs/cern.ch/work/n/nsaha/tmva/TMVA_HFgroup/tutorialTMVABntupleRunII_68/myTMVA/weights/TMVA_BDT_PbPb_pt_6p0_8p0.weights.xml",
      "/afs/cern.ch/work/n/nsaha/tmva/TMVA_HFgroup/tutorialTMVABntupleRunII_810/myTMVA/weights/TMVA_BDT_PbPb_pt_8p0_10p0.weights.xml",
      "/afs/cern.ch/work/n/nsaha/tmva/TMVA_HFgroup/tutorialTMVABntupleRunII_1015/myTMVA/weights/TMVA_BDT_PbPb_pt_10p0_15p0.weights.xml",
      "/afs/cern.ch/work/n/nsaha/tmva/TMVA_HFgroup/tutorialTMVABntupleRunII_1520/myTMVA/weights/TMVA_BDT_PbPb_pt_15p0_20p0.weights.xml",
      "/afs/cern.ch/work/n/nsaha/tmva/TMVA_HFgroup/tutorialTMVABntupleRunII_1520/myTMVA/weights/TMVA_BDT_PbPb_pt_15p0_20p0.weights.xml"
      };*/

    const char*path[1]={
			//"/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/newBDTG/TMVAClassification_PbPb_12p5to15/TMVAClassification_BDT_depth2_trees450_pTpT12p5to15.weights.xml"
			//"/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/newBDTG/TMVAClassification_PbPb_6to8/TMVAClassification_BDT_depth5_trees350_pTpT6to8.weights.xml"
			//"/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/newBDTG/TMVAClassification_PbPb_6to8/TMVAClassification_BDT.weights.xml"
      "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDTG_Training_files_2025/TMVAClassification_PbPb_10pT12/TMVAClassification_BDTG.weights.xml"
    };
    
    Double_t mvaFi=0.0;
    
    TH1F * h_dmass[CENTBIN][N_PTBIN][nbin];
    
    Float_t dmass[nbin];
    TDirectory * cent_dir[CENTBIN];
    TDirectory * pt_dir[N_PTBIN];
    
    for( int icent = 0; icent< CENTBIN; icent++){       
      for(int ipt=0; ipt<N_PTBIN; ipt++){
	for (int ibdt=0; ibdt<nbin; ibdt++){
	  h_dmass[icent][ipt][ibdt]=new TH1F(Form("LcMass_%s_%s_%s",label_cent[icent], label_pTbin[ipt], bdt[ibdt]), Form("LcMass_%s_%s_%s",label_cent[icent], label_pTbin[ipt], bdt[ibdt]), 40, 2.18, 2.5);
	  
	}
      }
    }
    
    
  TH3D *h_binning = new TH3D("h_binning","h_binning", CENTBIN, centbinning, N_PTBIN, ptbinning, nbin, BDT_cuts);
  
  auto start = high_resolution_clock::now();
  
  TString Str;
  ifstream fpr(Form("%s",input_file.Data()), ios::in);
  
  if(!fpr.is_open()){
    cout << "List of input files not found!" << endl;
    return;
  }
  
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
      cout << "Adding file:--- " << *listIterator << "--- to the chains" << endl;      
      tree->Add(*listIterator);
    }
  
  
  const Int_t MAX=20000;
  float D_mass = 0;
  Int_t centrality;
  Int_t Dsize;
  //Int_t Dgen[MAX];
   
  Float_t Dmass[MAX], Dpt[MAX], Dalpha[MAX], DsvpvDistance[MAX], DsvpvDisErr[MAX], Dchi2ndf[MAX], Ddca[MAX], Dchi2cl[MAX], Ddtheta[MAX], Dd0[MAX], Ddxyz[MAX], DvtxZ[MAX], Dlxy[MAX], DtktkResmass[MAX], DtktkRespt[MAX], DtktkRes_chi2ndf[MAX], DtktkRes_chi2cl[MAX], DtktkRes_alpha[MAX], DtktkRes_svpvDistance[MAX], DtktkRes_svpvDisErr[MAX], Dtrk1Pt[MAX], Dtrk2Pt[MAX], Dtrk3Pt[MAX], Dtrk1PtErr[MAX], Dtrk2PtErr[MAX], Dtrk3PtErr[MAX], Dy[MAX], Dtrk1Eta[MAX],Dtrk2Eta[MAX], Dtrk3Eta[MAX];   
   
  tree->SetBranchAddress("centrality", &centrality);
  tree->SetBranchAddress("Dsize", &Dsize);
  tree->SetBranchAddress("Dmass", &Dmass);
  //tree->SetBranchAddress("Dgen", &Dgen);
  tree->SetBranchAddress("Dy", &Dy);
  tree->SetBranchAddress("Dpt", &Dpt);
  tree->SetBranchAddress("Dalpha", &Dalpha);
  tree->SetBranchAddress("DsvpvDistance", &DsvpvDistance);
  tree->SetBranchAddress("DsvpvDisErr", &DsvpvDisErr);
  //tree->SetBranchAddress("Dchi2ndf", &Dchi2ndf);
  tree->SetBranchAddress("Dchi2cl", &Dchi2cl);
  tree->SetBranchAddress("Dtrk1Eta", &Dtrk1Eta);
  tree->SetBranchAddress("Dtrk2Eta", &Dtrk2Eta);
  tree->SetBranchAddress("Dtrk3Eta", &Dtrk3Eta);
  tree->SetBranchAddress("Dtrk1Pt", &Dtrk1Pt);
  tree->SetBranchAddress("Dtrk2Pt", &Dtrk2Pt);
  tree->SetBranchAddress("Dtrk3Pt", &Dtrk3Pt);
  
  tree->SetBranchStatus("*", 0);
  
  for (const auto& p : {"centrality","Dsize","Dmass","Dy" ,"Dpt", "Dalpha", "DsvpvDistance", "DsvpvDisErr", "Dchi2cl", "Dtrk1Eta", "Dtrk2Eta", "Dtrk3Eta", "Dtrk1Pt", "Dtrk2Pt", "Dtrk3Pt"})
    tree->SetBranchStatus(p, 1);
  
   
   //You need to define exactly same variables as used in BDT training      
  Float_t dlengthsign_,dchi2cl_,dautrk1Pt_,dautrk2Pt_,dautrk3Pt_,dalpha_,dautrkratio_,dautrksum_, dautrksumr_,dpt_,dautrk1ratio_,dautrk2ratio_,dautrk3ratio_,cosdalpha_,trakrat_ ;
   
   TMVA::Tools::Instance();
   TMVA::Reader *reader[CENTBIN][N_PTBIN];

   for(int icent = 0; icent<CENTBIN; icent++){
     for(int ipt = 0; ipt<N_PTBIN; ipt++){
     reader[icent][ipt] = new TMVA::Reader( "!Color:!Silent" );
     }
   }

   for(int icent = 0; icent<CENTBIN; icent++){
     for(int ipt = 0; ipt<N_PTBIN; ipt++){
       //reader[icent][ipt]->AddVariable( "dlengthsign", &dlengthsign_ );
       //reader[icent][ipt]->AddVariable( "dalpha", &dalpha_ );
       //reader[icent][ipt]->AddVariable( "dchi2cl", &dchi2cl_ );
       //reader[icent][ipt]->AddVariable( "dautrk1Pt", &dautrk1Pt_ );
       //reader[icent][ipt]->AddVariable( "dautrk2Pt", &dautrk2Pt_ );
       //reader[icent][ipt]->AddVariable( "dautrk3Pt", &dautrk3Pt_ );
       //reader[icent][ipt]->AddVariable( "TMath::Abs((dautrk1Pt-dautrk2Pt)/(dautrk1Pt+dautrk2Pt))", &dautrkratio_ );
       //reader[icent][ipt]->BookMVA(Form("BDT_%d%d",icent, ipt ), path[ipt]);

       //reader[icent][ipt]->AddVariable("dpt", &dpt_);
       //reader[icent][ipt]->AddVariable( "TMath::Abs((dautrk1Pt-dautrk2Pt)/(dautrk1Pt+dautrk2Pt))", &dautrkratio_ ); 
       reader[icent][ipt]->AddVariable("TMath::Log10(dlengthsign)", &dlengthsign_);
       reader[icent][ipt]->AddVariable("dchi2cl", &dchi2cl_);
       reader[icent][ipt]->AddVariable("dalpha", &dalpha_);
       //reader[icent][ipt]->AddVariable( "TMath::Abs((dautrk1Pt-dautrk2Pt)/(dautrk1Pt+dautrk2Pt))", &dautrkratio_ );
       //reader[icent][ipt]->AddVariable("TMath::Log10(dlengthsign)", &dlengthsign_);
       //reader[icent][ipt]->AddVariable("dpt", &dpt_);
       //reader[icent][ipt]->AddVariable("dchi2cl", &dchi2cl_);
       //reader[icent][ipt]->AddVariable("dalpha", &dalpha_);
       reader[icent][ipt]->AddVariable("dautrk1Pt/dpt", &dautrk1Pt_);
       reader[icent][ipt]->AddVariable("dautrk2Pt/dpt", &dautrk2Pt_);
       //reader[icent][ipt]->AddVariable("dautrk3Pt/dpt", &dautrk3Pt_);
       //reader[icent][ipt]->AddVariable("TMath::Log10(dlengthsign)", &dlengthsign_);
       //reader[icent][ipt]->AddVariable( "TMath::Abs((dautrk1Pt-dautrk2Pt)/(dautrk1Pt+dautrk2Pt))", &dautrkratio_ );
       reader[icent][ipt]->AddVariable("TMath::Abs(dautrk1Pt+dautrk2Pt+dautrk3Pt)", &dautrksum_);
       //reader[icent][ipt]->AddVariable("TMath::Abs(dautrk1Pt+dautrk2Pt+dautrk3Pt)/dpt", &dautrksumr_); 
       //reader[icent][ipt]->AddVariable( "TMath::Abs((dautrk1Pt-dautrk2Pt)/(dautrk1Pt+dautrk2Pt))", &dautrkratio_ );
       //reader[icent][ipt]->AddVariable("dautrk1Pt / (dautrk1Pt + dautrk2Pt + dautrk3Pt)", &dautrk1ratio_);
       //reader[icent][ipt]->AddVariable("dautrk2Pt / (dautrk1Pt + dautrk2Pt + dautrk3Pt)", &dautrk2ratio_);
       //reader[icent][ipt]->AddVariable("dautrk3Pt / (dautrk1Pt + dautrk2Pt + dautrk3Pt)", &dautrk3ratio_);
       //reader[icent][ipt]->AddVariable("TMath::Cos(dalpha)", &cosdalpha_);
       reader[icent][ipt]->AddVariable("dautrk1Pt/dautrk2Pt + dautrk1Pt/dautrk3Pt + dautrk2Pt/dautrk3Pt", &trakrat_);

       //reader[icent][ipt]->AddVariable("TMath::Abs(dautrk1Pt+dautrk2Pt+dautrk3Pt)/dpt", &dautrksum_);
       reader[icent][ipt]->BookMVA(Form("BDT_%d%d",icent, ipt ), path[ipt]); 
       
       
     }
   }
   
   Int_t nevent =tree->GetEntries();

   
   for (int ievt =0; ievt < nevent; ievt++)
     {
       tree->GetEntry(ievt);
       
       if (centrality < min_cent[0] || centrality >= max_cent[CENTBIN-1]) continue;
       
       Int_t i_cent = (h_binning->GetXaxis()->FindBin(centrality))-1;
       
       int np = Dsize;
       for (int j =0; j < np; j++)
	 {
	   //-------------------------------------------------------------------
	   if (TMath::IsNaN(TMath::Log10(DsvpvDistance[j]/DsvpvDisErr[j]))) continue;
	   if (TMath::IsNaN(Dtrk1Pt[j]+Dtrk2Pt[j]+Dtrk3Pt[j])) continue;
	   //if ((Dtrk1Pt[j] + Dtrk2Pt[j] + Dtrk3Pt[j]) == 0) continue;
	   if (TMath::IsNaN(Dtrk1Pt[j]) || TMath::IsNaN(Dtrk2Pt[j]) || TMath::IsNaN(Dtrk3Pt[j])) continue;

	   //dautrkratio_= TMath::Abs((Dtrk1Pt[j]-Dtrk2Pt[j])/(Dtrk1Pt[j]+Dtrk2Pt[j]));
	   //dpt_=Dpt[j];
	   //dlengthsign_ =(TMath::Log10(DsvpvDistance[j]/DsvpvDisErr[j])) ;
	   //dchi2cl_ = Dchi2cl[j];
	   //dautrk1Pt_ = Dtrk1Pt[j]/Dpt[j];
	   //dautrk2Pt_ = Dtrk2Pt[j]/Dpt[j];
	   //dautrk3Pt_ = Dtrk3Pt[j]/Dpt[j];
	   //dalpha_ = Dalpha[j];
	   //dautrkratio_= TMath::Abs((Dtrk1Pt[j]-Dtrk2Pt[j])/(Dtrk1Pt[j]+Dtrk2Pt[j]));
	   //dautrksum_=TMath::Abs(Dtrk1Pt[j]+Dtrk2Pt[j]+Dtrk3Pt[j])/Dpt[j];
	   
	   //dpt_ = Dpt[j];
	   dchi2cl_ = Dchi2cl[j];
	   dalpha_ = Dalpha[j];
	   dautrk1Pt_ = Dtrk1Pt[j] / Dpt[j];
	   dautrk2Pt_ = Dtrk2Pt[j] / Dpt[j];
	   dautrk3Pt_ = Dtrk3Pt[j] / Dpt[j];
	   dlengthsign_ = TMath::Log10(DsvpvDistance[j] / DsvpvDisErr[j]);
	   //dautrkratio_ = TMath::Abs((Dtrk1Pt[j] - Dtrk2Pt[j]) / (Dtrk1Pt[j] + Dtrk2Pt[j]));
	   dautrksum_ = TMath::Abs(Dtrk1Pt[j] + Dtrk2Pt[j] + Dtrk3Pt[j]);
	   dautrksumr_ = TMath::Abs(Dtrk1Pt[j] + Dtrk2Pt[j] + Dtrk3Pt[j])/Dpt[j];
	   dautrkratio_ = (Dtrk1Pt[j]-Dtrk2Pt[j])/(Dtrk1Pt[j]+Dtrk2Pt[j]);
	   dautrk1ratio_ = Dtrk1Pt[j] / (Dtrk1Pt[j] + Dtrk2Pt[j] + Dtrk3Pt[j]);
	   dautrk2ratio_ = Dtrk2Pt[j] / (Dtrk1Pt[j] + Dtrk2Pt[j] + Dtrk3Pt[j]);
	   dautrk3ratio_ = Dtrk3Pt[j] / (Dtrk1Pt[j] + Dtrk2Pt[j] + Dtrk3Pt[j]);
	   cosdalpha_ = TMath::Cos(Dalpha[j]);
	   trakrat_ = Dtrk1Pt[j]/Dtrk2Pt[j] + Dtrk1Pt[j]/Dtrk3Pt[j] + Dtrk2Pt[j]/Dtrk3Pt[j];
	   
	   //---------------------------------------------------------------------

	   if (fabs(Dy[j]) > 1.0)continue;
	   if (fabs(Dtrk1Eta[j]) > 1.2)continue;
	   if (fabs(Dtrk2Eta[j]) > 1.2)continue;
	   if (fabs(Dtrk3Eta[j]) > 1.2)continue;
	   if (Dalpha[j] > 0.356) continue;
	   if (Dchi2cl[j] < 0.14) continue;
	   //if (DsvpvDistance[j]/DsvpvDisErr[j] < 2.5 ) continue;
	   if (TMath::Log10(DsvpvDistance[j] / DsvpvDisErr[j]) < 0.483) continue;
	   if (Dpt[j] > max_pTbin[N_PTBIN-1] || Dpt[j] < min_pTbin[0]) continue;
	   
	   Int_t i_pt=(h_binning->GetYaxis()->FindBin(Dpt[j]))-1;
	   	   
	   mvaFi = reader[i_cent][i_pt]->EvaluateMVA( Form("BDT_%d%d",i_cent, i_pt) );
	   
	   for(int ibdt=0; ibdt<nbin; ibdt++){
	     if(mvaFi > BDT_cuts[ibdt]) 
	       {
		 h_dmass[i_cent][i_pt][ibdt]->Fill(Dmass[j]);
	       }
	   }
	 }//---particle loop--
       
     }//---event loop---
   
   delete tree;

   for(int icent=0; icent<CENTBIN; icent++){
     for(int k = 0; k<N_PTBIN; k++){
       delete reader[icent][k];
     }
   }

   fout->cd();  
   
   for(int icent =0; icent<CENTBIN; icent++){
     cent_dir[icent]= fout->mkdir(Form("Directory_%s", label_cent[icent]));        
     cent_dir[icent]->cd();

     for(int ipt=0; ipt<N_PTBIN; ipt++){
       pt_dir[ipt]=cent_dir[icent]->mkdir(Form("Mass_%s_%s", label_cent[icent], label_pTbin[ipt]));
       pt_dir[ipt]->cd();       

       for(int ibdt=0; ibdt<nbin; ibdt++){
	 h_dmass[icent][ipt][ibdt]->Write();  
	 //h_phimass[icent][ipt][ibdt]->Write();
       }
     }
   }

   fout->Close();
   
   auto stop = high_resolution_clock::now();
   auto duration = duration_cast<minutes>(stop - start);
   
   cout << "Total time taken: "<< duration.count() << "minutes" << endl;
   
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
      itxtout = atoi(argv[2]);  // Corrected here
      outfile = argv[3];

      BDT_scan_final_forLc(inputfile, itxtout, outfile);
    }
  return 0;
}
