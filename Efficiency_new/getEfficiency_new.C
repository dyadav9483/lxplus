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
Double_t min_centbin[N_CENTBIN]={ 60.0 };
Double_t max_centbin[N_CENTBIN]={ 100.0 };
Double_t centbinning[N_CENTBIN+1]={ 60.0, 100.0 };

//const int N_CENTBIN_ = 4;
//Double_t centbinning_[N_CENTBIN_+1]={ 30.0, 35.0, 40.0, 45.0, 50.0 };

const int N_CENTBIN_ = 1;
Double_t centbinning_[N_CENTBIN_+1]={ 60.0, 100.0 };

const int N_PTBIN = 6;
Double_t min_pTbin[N_PTBIN]={ 4.0, 6.0, 8.0, 10.0, 15.0, 25.0};
Double_t max_pTbin[N_PTBIN]={6.0, 8.0, 10.0, 15.0, 25.0, 40.0};
Double_t ptbinning[N_PTBIN+1]={ 4.0, 6.0, 8.0, 10.0, 15.0, 25.0, 40.0};

const int N_PTBIN_ = 13;
Double_t ptbinning_[N_PTBIN_+1]= {4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 12.5, 15.0, 17.5, 20.0, 25.0, 30.0, 40.0};

//const int N_PTBIN_ = 21;                                                                                  
//Double_t ptbinning_[N_PTBIN_+1]= {4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 11.0, 12.0, 13.0,14.0,15.0,16.0,17.0,18.0,19.0, 20.0,22.5, 25.0,27.5, 30.0, 40.0};


//const int N_PTBIN_ =6;
//Double_t ptbinning_[N_PTBIN_+1]={ 4.0, 6.0, 8.0, 10.0, 15.0, 25.0, 40.0};

const int N_DCABIN = 1;
Float_t min_Dcabin[N_DCABIN]={0.0};
Float_t max_Dcabin[N_DCABIN]={100.0};
TString label_Dcabin[N_DCABIN]={"0to100"};
TString Dcabin[N_DCABIN]={"0.0 < dcaSig < 100.0"};
Double_t dcabinning[N_DCABIN+1]={0.0, 100.0};


TH3D *h_binning = new TH3D("centbins","",N_CENTBIN, centbinning, N_PTBIN, ptbinning, N_DCABIN, dcabinning);

Double_t GetBDTCut(Double_t pt, Int_t centrality) {
  
  Double_t bdtcut = -1.;
  Double_t bdtcut_30_50[N_PTBIN] = {0.242, 0.167, 0.069, 0.088, 0.010, -0.46};
  Double_t ptBDTbin[N_PTBIN+1] = {4.0, 6.0, 8.0, 10.0, 15.0, 25.0, 40.0};

  if (centrality >= 60 && centrality < 100) {  // FIXED CONDITION
    
    for (int i=0; i<N_PTBIN; i++) {
      if (pt >= ptBDTbin[i] && pt < ptBDTbin[i+1]) {
        bdtcut = bdtcut_30_50[i];
        break;
      }
    }
  }
  return bdtcut;
}


void getEfficiency(TString input_file, int itxtoutFile, TString out_file){

  TH1::StatOverflows(kTRUE);
  TH2::StatOverflows(kTRUE);
  TH3::StatOverflows(kTRUE);

  TEfficiency* pEff_cent3050 = new TEfficiency("eff_cent3050","Efficiency 30-50%;p_{T}(GeV/c);Efficiency", N_PTBIN_, ptbinning_);
  //TEfficiency* pEff_2D = new TEfficiency("eff_2D","Efficiency;p_{T}(GeV/c);Centrality;Efficiency", N_PTBIN_, ptbinning_, N_CENTBIN_, centbinning_);
  TH1D *h_ptgen_cent3050 = new TH1D("ptgen_cent3050","pT",N_PTBIN_, ptbinning_);
   h_ptgen_cent3050->Sumw2();
  TH1D *h_ptreco_cent3050 = new TH1D("ptreco_cent3050","pT",N_PTBIN_, ptbinning_);
  h_ptreco_cent3050->Sumw2();
  TH1D *h_ptreco_cent3050_woBDT = new TH1D("ptreco_cent3050_woBDT","pT",N_PTBIN_, ptbinning_);
  h_ptreco_cent3050_woBDT->Sumw2();

  TH2D *h_centptreco_withoutBDT = new TH2D("centptreco_withoutBDT",";cent;pT",N_CENTBIN_, centbinning_, N_PTBIN_, ptbinning_);
  h_centptreco_withoutBDT->Sumw2();
  TH2D *h_centptreco = new TH2D("centptreco",";cent;pT",N_CENTBIN_, centbinning_, N_PTBIN_, ptbinning_);
  h_centptreco->Sumw2();
  TH2D *h_centptgen = new TH2D("centptgen",";cent;pT",N_CENTBIN_, centbinning_, N_PTBIN_, ptbinning_);
  h_centptgen->Sumw2();

  const char* date = "MAY10";
  //TString outputfile = "output_PtCentEff.root";
  std::string outfilename = Form("%s/output_Prompt_PtCentEff_%s_%d" , out_file.Data(), date, itxtoutFile);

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
 Int_t centrality;
  
 Int_t Dsize, Gsize;
 Int_t Dgen[MAX], GisSignal[MAX], GpdgId[MAX], GBAncestorpdgId[MAX];
 
 Float_t Dtrk3Pt[MAX];
 Float_t Dtrk1Eta[MAX];
 Float_t Dtrk2Eta[MAX];
 Float_t Dtrk3Eta[MAX];
 Float_t Dmass[MAX], Dpt[MAX], Dy[MAX], Dalpha[MAX], DsvpvDistance[MAX], DsvpvDisErr[MAX], Dchi2ndf[MAX], Ddca[MAX], Dchi2cl[MAX], Ddtheta[MAX], Dd0[MAX], Ddxyz[MAX], DvtxZ[MAX], Dlxy[MAX], DtktkResmass[MAX], Dtrk1Pt[MAX], Dtrk2Pt[MAX], Dtrk1PtErr[MAX], Dtrk2PtErr[MAX], Gpt[MAX], Gphi[MAX], Geta[MAX], Gy[MAX];
 
 tree->SetBranchAddress("centrality", &centrality);
 tree->SetBranchAddress("Dsize", &Dsize);
 tree->SetBranchAddress("Dmass", &Dmass);
 tree->SetBranchAddress("Dgen", &Dgen);
 tree->SetBranchAddress("Dpt", &Dpt);
 tree->SetBranchAddress("Dy", &Dy);
 tree->SetBranchAddress("Dalpha", &Dalpha);
 tree->SetBranchAddress("DsvpvDistance", &DsvpvDistance);
 tree->SetBranchAddress("DsvpvDisErr", &DsvpvDisErr);
 tree->SetBranchAddress("Ddtheta", &Ddtheta);
 tree->SetBranchAddress("Dchi2cl", &Dchi2cl);
 tree->SetBranchAddress("Dchi2ndf", &Dchi2ndf);
 //tree->SetBranchAddress("Ddca", &Ddca);
 
 tree->SetBranchAddress("Dtrk1Pt", &Dtrk1Pt);
 tree->SetBranchAddress("Dtrk2Pt", &Dtrk2Pt);
 tree->SetBranchAddress("Dtrk3Pt", &Dtrk3Pt);

 tree->SetBranchAddress("Dtrk1Eta", &Dtrk1Eta);
 tree->SetBranchAddress("Dtrk2Eta", &Dtrk2Eta);
 tree->SetBranchAddress("Dtrk3Eta", &Dtrk3Eta);

 tree->SetBranchAddress("Gsize", &Gsize);
 tree->SetBranchAddress("Geta", &Geta);
 tree->SetBranchAddress("Gpt", &Gpt);

 tree->SetBranchAddress("GisSignal", &GisSignal);
 tree->SetBranchAddress("GpdgId", &GpdgId);

 tree->SetBranchAddress("GBAncestorpdgId", &GBAncestorpdgId);
 tree->SetBranchAddress("Gy", &Gy);

 tree->SetBranchStatus("*", 0);
 for (const auto& p : {"centrality","Dsize", "Dmass", "Dgen", "Dpt", "Dy", "Dalpha", "DsvpvDistance", "DsvpvDisErr" , "Ddtheta" ,"Dchi2cl", "Dchi2ndf" ,  "Dtrk1Pt", "Dtrk2Pt", "Dtrk3Pt" ,"Dtrk1Eta", "Dtrk2Eta", "Dtrk3Eta", "Gsize", "Geta", "Gpt", "GisSignal", "GpdgId", "GBAncestorpdgId", "Gy"})
   tree->SetBranchStatus(p, 1);

   const char *path[6]={
   "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_files/BDT_Files/pt4to6/TMVAClassification_BDT.weights.xml",
   "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_files/BDT_Files/pt6to8/TMVAClassification_BDT.weights.xml",
   "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_files/BDT_Files/pt8to10/TMVAClassification_BDT.weights.xml",
   "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_files/BDT_Files/pt10to15/TMVAClassification_BDT.weights.xml",
   "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_files/BDT_Files/pt15to25/TMVAClassification_BDT.weights.xml",
   "/afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_files/BDT_Files/pt25to40/TMVAClassification_BDT.weights.xml"
 };

 Float_t dlengthsign_, dalpha_, dtheta_, dchi2cl_;
 Float_t dautrk1Pt_, dautrk2Pt_, dautrk3Pt_, dpt_;
 Float_t log10_dlengthsign_, dauPt_sum_over_dpt_, dauPt_ratio_sum_;
 
   TMVA::Tools::Instance();
   TMVA::Reader *reader[N_CENTBIN][N_PTBIN];
   
   for(int icent =0; icent< N_CENTBIN; icent++){
     for(int ipt = 0; ipt<N_PTBIN; ipt++){
       reader[icent][ipt] = new TMVA::Reader( "!Color:!Silent" );
     }
   }
   
   for(int icent =0; icent< N_CENTBIN; icent++){
     for(int ipt = 0; ipt<N_PTBIN; ipt++){

       reader[icent][ipt]->AddVariable("TMath::Log10(dlengthsign)", &log10_dlengthsign_);
       reader[icent][ipt]->AddVariable("dalpha", &dalpha_);
       reader[icent][ipt]->AddVariable("dchi2cl", &dchi2cl_);
       reader[icent][ipt]->AddVariable("dtheta", &dtheta_);
       reader[icent][ipt]->AddVariable("(dautrk1Pt+dautrk2Pt+dautrk3Pt)/dpt", &dauPt_sum_over_dpt_);
       reader[icent][ipt]->AddVariable("(dautrk1Pt/dautrk2Pt)+(dautrk2Pt/dautrk3Pt)+(dautrk3Pt/dautrk1Pt)", &dauPt_ratio_sum_);
       reader[icent][ipt]->BookMVA(Form("BDT_%d%d", icent, ipt), path[ipt]);
       
     }
   }
  
   Int_t nevent =tree->GetEntries();
   std::cout<<"nevent="<<nevent<<std::endl;
   
   for (int ievt =0; ievt < nevent; ievt++)
     {
      tree->GetEntry(ievt);

      //if (centrality < 30 || centrality >= 50) continue;
       
      if(ievt%1000==0)
	printf("current entry of RECOLOOP = %lld out of %lld : %.3f %%\n", ievt, nevent, (Double_t)ievt / nevent * 100);
      

      //if (centrality > max_centbin[N_CENTBIN-1] || centrality <= min_centbin[N_CENTBIN-1]) continue;
      Int_t i_centbin = (h_binning->GetXaxis()->FindBin(centrality))-1;
      if (i_centbin < 0 || i_centbin >= N_CENTBIN) continue;
      Int_t np = Dsize;
      
      for(int j = 0; j< np; j++){
	//cout<<"Centrility is = "<<centrality<<endl;
	Int_t i_pTbin = (h_binning->GetYaxis()->FindBin(Dpt[j]))-1;
	if (i_pTbin < 0 || i_pTbin >= N_PTBIN) continue;
	if (TMath::IsNaN(DsvpvDistance[j]/DsvpvDisErr[j])) continue;
		
	//if (Dpt[j] <= 0) continue;
	//if (DsvpvDisErr[j] == 0) continue;
	if (Dgen[j] != 23333) continue;
	if (fabs(Dy[j]) > 1.0) continue;
	if (fabs(Dtrk1Eta[j]) > 1.2) continue;
	if (fabs(Dtrk2Eta[j]) > 1.2) continue;
	if (fabs(Dtrk3Eta[j]) > 1.2) continue;

	
       if (DsvpvDisErr[j] == 0) continue;
       if (Dtrk1Pt[j] == 0) continue;
       if (Dtrk2Pt[j] == 0) continue;
       if (Dtrk3Pt[j] == 0) continue;
       if (Dpt[j] == 0) continue;
       //if (TMath::Log10(DsvpvDistance[i] / DsvpvDisErr[i]) < 0.429) continue;
     
       //if (Dalpha[i] > 0.356) continue;   
       log10_dlengthsign_ = TMath::Log10(DsvpvDistance[j] / DsvpvDisErr[j]);
       if (TMath::IsNaN(log10_dlengthsign_)) continue;

       dalpha_ = Dalpha[j];
       if (TMath::IsNaN(dalpha_)) continue;

       dtheta_ = Ddtheta[j];
       if (TMath::IsNaN(dtheta_)) continue;

       dchi2cl_ = Dchi2cl[j];
       if (TMath::IsNaN(dchi2cl_)) continue;

       // FIXED: Use all three track Pt values                                                                    
       
       
       dauPt_sum_over_dpt_ = (Dtrk1Pt[j] + Dtrk2Pt[j] + Dtrk3Pt[j]) / Dpt[j];
       if (TMath::IsNaN(dauPt_sum_over_dpt_)) continue;

       dauPt_ratio_sum_ = Dtrk1Pt[j]/Dtrk2Pt[j] + Dtrk2Pt[j]/Dtrk3Pt[j] + Dtrk3Pt[j]/Dtrk1Pt[j];
       if (TMath::IsNaN(dauPt_ratio_sum_)) continue;
       /*
       // Print all values
std::cout << "j=" << j 
          << ", log10_dlengthsign_=" << log10_dlengthsign_
          << ", dalpha_=" << dalpha_
          << ", dtheta_=" << dtheta_
          << ", dchi2cl_=" << dchi2cl_
          << ", dauPt_sum_over_dpt_=" << dauPt_sum_over_dpt_
          << ", dauPt_ratio_sum_=" << dauPt_ratio_sum_ << std::endl;
       */
       double mvaFi = reader[i_centbin][i_pTbin]->EvaluateMVA(Form("BDT_%d%d",i_centbin, i_pTbin));
       
       //if(centrality>=30 && centrality<50){h_ptreco_cent3050_woBDT->Fill(Dpt[j]);};// ,1.0/datamccor->Eval(pT[j]));
       
       if(mvaFi < GetBDTCut(Dpt[j],centrality)) continue;
       if(centrality>=60 && centrality<100){h_ptreco_cent3050->Fill(Dpt[j]);};// ,1.0/datamccor->Eval(pT[j]));
       //h_ptreco_cent3050->Fill(Dpt[j]);
       h_centptreco->Fill(centrality,Dpt[j]);//,1.0/datamccor->Eval(pT[j]));             
       pEff_cent3050->Fill(true, Dpt[j]);
       //pEff_2D->Fill(true, Dpt[j], centrality);
       //h_centetaeff->Fill(centrality,Dy[j]);
	 //h_ptetaeff->Fill(Dpt[j],Dy[j]);
      
       
      }
     }

   // At the end of the function, add:
   for(int icent =0; icent< N_CENTBIN; icent++){
     for(int ipt = 0; ipt<N_PTBIN; ipt++){
       delete reader[icent][ipt];
     }
   }
   
   Int_t n_entries = tree->GetEntries();
   for(int i=0;i<n_entries;i++) {
     tree->GetEntry(i);
     //if (centrality < 30 || centrality >= 50) continue;
     
     if(i%1000==0) 
       printf("current entry of GENLOOP = %lld out of %lld : %.3f %%\n", i, n_entries, (Double_t)i / n_entries * 100);

     Int_t ngen=Gsize;

     for(int j=0;j<ngen;j++)
       {
	 if (fabs(Gy[j]) > 1.0 ) continue;
         //if (fabs(Geta[j]) > 1.0 ) continue;
	 
         if (Gpt[j] > max_pTbin[N_PTBIN-1] || Gpt[j] < min_pTbin[0]) continue;
         if (GisSignal[j]<15 || GisSignal[j]> 16) continue;
         if (fabs(GpdgId[j]) != 4122)   continue;
	 

	 double weight=1.0;// /datamccor->Eval(GpT[j]);
	 
	 //double wcent=centcorr->Eval(centrality1);
	 //jpT= h_ptcorr->GetXaxis()->FindBin(Gpt[j]);

	 //wpt = k[jpT]*Gpt[j]+a[jpT];


	 if(centrality>=60 && centrality<100){h_ptgen_cent3050->Fill(Gpt[j]);};// ,1.0/datamccor->Eval(pT[j]));                                     
	 //h_ptgen_cent3050->Fill(Gpt[j]);
	 h_centptgen->Fill(centrality, Gpt[j]);
	 pEff_cent3050->Fill(false, Gpt[j]);
	 //pEff_2D->Fill(false, Gpt[j], centrality);

       }  
   }

   TH2D* efficiency_2d = (TH2D*)h_centptreco->Clone("efficiency_2d");
   efficiency_2d->Divide(h_centptgen);
   
   TFile *fout = new TFile(Form("%s.root", outfilename.c_str()),"recreate");
   fout->cd();
   
   h_ptgen_cent3050->Write();
   h_ptreco_cent3050->Write();

   h_ptreco_cent3050_woBDT->Write();

   h_centptreco_withoutBDT->Write();
   h_centptreco->Write();
   h_centptgen->Write();
   efficiency_2d->Write();
   pEff_cent3050->Write();
   //pEff_2D->Write();

   fout->Close();


}// THE END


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

      getEfficiency(inputfile, itxtout, outfile);
    }
  return 0;
}
