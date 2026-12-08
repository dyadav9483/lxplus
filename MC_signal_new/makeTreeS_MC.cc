#include <iostream>
#include "TROOT.h"
#include "TObject.h"
#include "TFile.h"
#include "TTree.h"
#include "TChain.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TMath.h"
#include "TVector.h"
#include <cstdlib>
#include <string>
#include "TString.h"
#include "TMVA/Reader.h"
#include "TMVA/Tools.h"
#include <chrono>
#include <ctime>
#include <fstream>
#include "TSystem.h"

using namespace std;
using namespace std::chrono;

void makeTreeS_MC(TString input_file, int itxtoutFile, TString out_file) //2456
{
    TH1::SetDefaultSumw2();
    TH2::SetDefaultSumw2();

    auto start = high_resolution_clock::now();
    /*
    const Int_t PTBIN = 2;//7
    Double_t min_pTbin[PTBIN] = {4.0,15.0}; //6.0,8.0,10.0,12.5,15.0,20.0,30.0
    Double_t max_pTbin[PTBIN] = {15.0,50.0 };//8.0,10.0,12.5,15.0,20.0,30.0,40.0
    Double_t ptbining[PTBIN + 1] = {4.0, 15.0, 50.0 };//6.0,8.0, 10.0, 12.5, 15.0, 20.0, 30.0, 40.0
    const char *ptlabel[PTBIN] = {"pT4to15","pT15to50" };//"pT6to8", "pT8to10", "pT10to12p5", "pT12p5to15", "pT15to20", "pT20to30", "pT30to40"
    const char*pt[PTBIN+1] = {"4 < p_{T} < 15 GeV/c","15 < p_{T} <50 GeV/c" };//"6 < p_{T} < 8 GeV/c", "8 < p_{T} < 10 GeV/c", "10 < p_{T} < 12p5 GeV/c", "12p5 < p_{T} < 15 GeV/c", "15 < p_{T} < 20 GeV/c", "20 < p_{T} < 30 GeV/c", "30 < p_{T} < 40 GeV/c"
    */
        
    const Int_t PTBIN = 7;//7                                                                                                                                                                                                                          
    Double_t min_pTbin[PTBIN] = {2.0,4.0,6.0,8.0,10.0,15.0,25.0}; //6.0,8.0,10.0,12.5,15.0,25.0,30.0
    Double_t max_pTbin[PTBIN] = {4.0,6.0,8.0,10.0,15.0,25.0,40.0 };//8.0,10.0,12.5,15.0,25.0,30.0,40.0
    Double_t ptbining[PTBIN + 1] = {2.0, 4.0,6.0,8.0,10.0,15.0,25.0,40.0 };//6.0,8.0, 10.0, 12.5, 15.0, 25.0, 30.0, 40.0
    const char *ptlabel[PTBIN] = {"pT2to4","pT4to6","pT6to8", "pT8to10", "pT10to15","pT15to25","pT25to40" };//"pT6to8", "pT8to10", "pT10to12p5", "pT12p5to15", "pT15to25", "pT25to30", "pT30to40
    const char*pt[PTBIN+1] = {"2 < p_{T} < 4 GeV/c","4 < p_{T} < 6 GeV/c","6 < p_{T} < 8 GeV/c", "8 < p_{T} < 10 GeV/c","10 < p_{T} < 15 GeV/c","15 < p_{T} < 25 GeV/c " ,"25 < p_{T} < 40 GeV/c "};
    
    Float_t dmass;
    Float_t dlengthsign, dalpha, dca, dchi2ndf, dchi2cl, dtheta, dxyz, dvtxZ, dautrk1Pt, dautrk2Pt, dautrk3Pt, dautrk1PtErr, dautrk2PtErr, dautrk3PtErr, dautrk1Chi2ndf, dautrk2Chi2ndf,dautrk3Chi2ndf,dpt,dautrk1Eta,dautrk2Eta,dautrk3Eta;
    TTree *TreeS[PTBIN];

    TFile *fout = new TFile(Form("%s/TMVA_SkimTreeS_MC_%d.root", out_file.Data(), itxtoutFile), "recreate");

    TH1D * hbin = new TH1D("hbin", "",PTBIN, ptbining);

    
    for (int iout = 0; iout < PTBIN; iout++)
    {
        TreeS[iout] = new TTree(Form("TreeS_%s", ptlabel[iout]), Form("TreeS_%s", ptlabel[iout]));
        TreeS[iout]->Branch("dmass", &dmass, "dmass/F");
	TreeS[iout]->Branch("dpt", &dpt, "dpt/F");
        TreeS[iout]->Branch("dlengthsign", &dlengthsign, "dlengthsign/F");
        TreeS[iout]->Branch("dalpha", &dalpha, "dalpha/F");
        //TreeS[iout]->Branch("dca", &dca, "dca/F");
        TreeS[iout]->Branch("dchi2ndf", &dchi2ndf, "dchi2ndf/F");
        TreeS[iout]->Branch("dchi2cl", &dchi2cl, "dchi2cl/F");
        TreeS[iout]->Branch("dtheta", &dtheta, "dtheta/F");
        TreeS[iout]->Branch("dxyz", &dxyz, "dxyz/F");
        TreeS[iout]->Branch("dvtxZ", &dvtxZ, "dvtxZ/F");
	TreeS[iout]->Branch("dautrk1Pt", &dautrk1Pt, "dautrk1Pt/F");
        TreeS[iout]->Branch("dautrk2Pt", &dautrk2Pt, "dautrk2Pt/F");
        TreeS[iout]->Branch("dautrk3Pt", &dautrk3Pt, "dautrk3Pt/F");
        TreeS[iout]->Branch("dautrk1PtErr", &dautrk1PtErr, "dautrk1PtErr/F");
        TreeS[iout]->Branch("dautrk2PtErr", &dautrk2PtErr, "dautrk2PtErr/F");
        TreeS[iout]->Branch("dautrk3PtErr", &dautrk3PtErr, "dautrk3PtErr/F");
        TreeS[iout]->Branch("dautrk1Chi2ndf", &dautrk1Chi2ndf, "dautrk1Chi2ndf/F");
        TreeS[iout]->Branch("dautrk2Chi2ndf", &dautrk2Chi2ndf, "dautrk2Chi2ndf/F");
        TreeS[iout]->Branch("dautrk3Chi2ndf", &dautrk3Chi2ndf, "dautrk3Chi2ndf/F");
	// TreeS[iout]->Branch("dpt", &dpt, "dpt/F");
	TreeS[iout]->Branch("dautrk1Eta", &dautrk1Eta, "dautrk1Eta/F");
	TreeS[iout]->Branch("dautrk2Eta", &dautrk2Eta, "dautrk2Eta/F");
	TreeS[iout]->Branch("dautrk3Eta", &dautrk3Eta, "dautrk3Eta/F");



   
    }

    TH2D *h_binning = new TH2D("h_bining", "h_bining", 1, 0, 80, PTBIN, ptbining);

    TString Str;
    ifstream fpr(Form("%s", input_file.Data()), ios::in);

    if (!fpr.is_open())
    {
        cout << "List of input files not found!" << endl;
        return;
    }
    std::vector<TString> file_name_vector;
    string file_chain;
    while (getline(fpr, file_chain))
    {
        file_name_vector.push_back(file_chain);
    }
    TChain *tree = new TChain("Dfinder/ntLambdaCtopkpi");
    /*
    for (std::vector<TString>::iterator listIterator = file_name_vector.begin(); listIterator != file_name_vector.end(); listIterator++)
    {
        TFile *file = TFile::Open(*listIterator);
        if (!file || file->IsZombie())
        {
            cout << "Error opening file: " << *listIterator << endl;
            continue;
        }
        cout << "Adding file:--- " << *listIterator << "--- to the chains" << endl;
        tree->Add(*listIterator);
    }
    */
    //Diwakar add
    for (auto& file_name : file_name_vector)
    {
        cout << "Adding file: " << file_name << " to the chain" << endl;
        tree->Add(file_name);
    }
    
    const Int_t MAX = 20000;
    Int_t Dsize;
    Float_t Dmass[MAX];
    Int_t Dgen[MAX];
    Float_t Dpt[MAX];
    Float_t Deta[MAX];
    Float_t Dy[MAX]; // maine add kiya 
    Float_t Dalpha[MAX];
    Float_t DsvpvDistance[MAX];
    Float_t DsvpvDisErr[MAX];
    Float_t Dchi2ndf[MAX];
    Float_t Ddca[MAX];
    Float_t Dchi2cl[MAX];
    Float_t Ddtheta[MAX];
    Float_t Dd0[MAX];
    Float_t Ddxyz[MAX];
    Float_t DvtxZ[MAX];
    Float_t Dlxy[MAX];

    Float_t DtktkResmass[MAX];
    Float_t DtktkRespt[MAX];
    Float_t DtktkRes_chi2ndf[MAX];
    Float_t DtktkRes_chi2cl[MAX];
    Float_t DtktkRes_alpha[MAX];
    Float_t DtktkRes_svpvDistance[MAX];
    Float_t DtktkRes_svpvDisErr[MAX];
    Float_t Dtrk1Pt[MAX];
    Float_t Dtrk2Pt[MAX];
    Float_t Dtrk3Pt[MAX];
    Float_t Dtrk1PtErr[MAX];
    Float_t Dtrk2PtErr[MAX];
    Float_t Dtrk3PtErr[MAX];
    Float_t Dtrk1Chi2ndf[MAX];
    Float_t Dtrk2Chi2ndf[MAX];
    Float_t Dtrk3Chi2ndf[MAX];

    Float_t Dtrk1Eta[MAX];
    Float_t Dtrk2Eta[MAX];
    Float_t Dtrk3Eta[MAX];

    tree->SetBranchAddress("Dsize", &Dsize);
    tree->SetBranchAddress("Dmass", &Dmass);
    tree->SetBranchAddress("Dgen", &Dgen);
    tree->SetBranchAddress("Dpt", &Dpt);
    tree->SetBranchAddress("Deta", &Deta);
    tree->SetBranchAddress("Dalpha", &Dalpha);
    tree->SetBranchAddress("DsvpvDistance", &DsvpvDistance);
    tree->SetBranchAddress("DsvpvDisErr", &DsvpvDisErr);
    tree->SetBranchAddress("Dchi2ndf", &Dchi2ndf);
    tree->SetBranchAddress("Dchi2cl", &Dchi2cl);
    //tree->SetBranchAddress("Ddca", &Ddca);
    tree->SetBranchAddress("Ddtheta", &Ddtheta);
    //tree->SetBranchAddress("DtktkResmass", &DtktkResmass);
    //tree->SetBranchAddress("DtktkRespt", &DtktkRespt);
    //tree->SetBranchAddress("DtktkRes_alpha", &DtktkRes_alpha);
    // tree->SetBranchAddress("DtktkRes_chi2ndf", &DtktkRes_chi2ndf);
    //tree->SetBranchAddress("DtktkRes_chi2cl", &DtktkRes_chi2cl);
    //tree->SetBranchAddress("DtktkRes_svpvDistance", &DtktkRes_svpvDistance);
    //tree->SetBranchAddress("DtktkRes_svpvDisErr", &DtktkRes_svpvDisErr);
    tree->SetBranchAddress("Dtrk1Pt", &Dtrk1Pt);
    tree->SetBranchAddress("Dtrk2Pt", &Dtrk2Pt);
    tree->SetBranchAddress("Dtrk3Pt", &Dtrk3Pt);
    tree->SetBranchAddress("Dtrk1PtErr", &Dtrk1PtErr);
    tree->SetBranchAddress("Dtrk2PtErr", &Dtrk2PtErr);
    tree->SetBranchAddress("Dtrk3PtErr", &Dtrk3PtErr);
    tree->SetBranchAddress("Dtrk1Chi2ndf", &Dtrk1Chi2ndf);
    tree->SetBranchAddress("Dtrk2Chi2ndf", &Dtrk2Chi2ndf);
    tree->SetBranchAddress("Dtrk3Chi2ndf", &Dtrk3Chi2ndf);
    tree->SetBranchAddress("Dd0", &Dd0);
    tree->SetBranchAddress("Ddxyz", &Ddxyz);
    tree->SetBranchAddress("DvtxZ", &DvtxZ);
    tree->SetBranchAddress("Dlxy", &Dlxy);
    tree->SetBranchAddress("Dy", &Dy);
    tree->SetBranchAddress("Dtrk1Eta", &Dtrk1Eta);
    tree->SetBranchAddress("Dtrk2Eta", &Dtrk2Eta);
    tree->SetBranchAddress("Dtrk3Eta", &Dtrk3Eta);


    tree->SetBranchStatus("*", 0);
    for (const auto& p : {"Dsize", "Dmass", "Dgen", "Dpt","Deta", "Dalpha", "DsvpvDistance", "DsvpvDisErr", "Dchi2ndf", "Dchi2cl",  "Ddtheta", "Dtrk1Pt", "Dtrk2Pt", "Dtrk3Pt", "Dtrk1PtErr", "Dtrk2PtErr","Dtrk3PtErr", "Dtrk1Chi2ndf", "Dtrk2Chi2ndf", "Dtrk3Chi2ndf", "Dy","Dtrk1Eta","Dtrk2Eta","Dtrk3Eta"})
    tree->SetBranchStatus(p, 1);
    
    Long64_t n = tree->GetEntries();
    cout << "Reading Tree n=" << n << " entries.\n";
    for (Long64_t i = 0; i < n; i++)
    {
        tree->GetEntry(i);
        for (Int_t j = 0; j < Dsize; j++)
        {
	  if (Dgen[j] != 23333) continue;
	  if (TMath::IsNaN(TMath::Log10(DsvpvDistance[j] / DsvpvDisErr[j]))) continue;
	  //if (TMath::Abs(Dy[j]) > 1.0) continue;//1.0
          if (TMath::Abs(Dtrk1Eta[j]) > 1.2)continue;
          if (TMath::Abs(Dtrk2Eta[j]) > 1.2)continue;
          if (TMath::Abs(Dtrk3Eta[j]) > 1.2)continue;
	  if (TMath::Abs(Dy[j]) > 1.0) continue;
	  if (Dalpha[j] > 0.356) continue;//0.35
          //if (DsvpvDistance[j]/DsvpvDisErr[j] < 1.5 ) continue;//1.5
	  if (TMath::Log10(DsvpvDistance[j] / DsvpvDisErr[j]) < 0.429) continue;    
          //if (Dchi2cl[j]<0.14) continue;//0.14


	  if (Dpt[j] > max_pTbin[PTBIN - 1] || Dpt[j] < min_pTbin[0]) continue;
          //cout <<"After cut entries = "<< tree->GetEntry(i) << endl;

	  //if ( DsvpvDistance[j]/DsvpvDisErr[j] >2) continue;
	  //cout<<"Decay length is = "<<DsvpvDistance[j]<<endl;
	  //cout<<"Decay length error is = "<<DsvpvDisErr[j]<<endl;
	  //cout<<"Decay length significance is = "<<DsvpvDistance[j]/DsvpvDisErr[j]<<endl;
	  //cout<<"------------------------------------------------------------------------------------------------------"<<endl;
	  //if (Dchi2cl[j]>0.14) continue;
	  dmass = Dmass[j];
	  
	  dlengthsign = DsvpvDistance[j] / DsvpvDisErr[j];
	  dalpha = Dalpha[j];
	  
	  dchi2ndf = Dchi2ndf[j];
	  dchi2cl = Dchi2cl[j];
	  dtheta = Ddtheta[j];
	  dxyz = Ddxyz[j];
	  dvtxZ = DvtxZ[j];
	  dautrk1Pt = Dtrk1Pt[j];
	  dautrk2Pt = Dtrk2Pt[j];
	  dautrk3Pt = Dtrk3Pt[j];
	  dautrk1PtErr = Dtrk1PtErr[j];
	  dautrk2PtErr = Dtrk2PtErr[j];
	  dautrk3PtErr = Dtrk3PtErr[j];
	  dautrk1Chi2ndf = Dtrk1Chi2ndf[j];
	  dautrk2Chi2ndf = Dtrk2Chi2ndf[j];
	  dautrk3Chi2ndf = Dtrk3Chi2ndf[j];
	  dpt = Dpt[j];
	  dautrk1Eta = Dtrk1Eta[j];
	  dautrk2Eta = Dtrk1Eta[j];
	  dautrk3Eta = Dtrk1Eta[j];
	  
	  int i_ptbin = hbin->GetXaxis()->FindBin(Dpt[j])-1;

	  TreeS[i_ptbin]->Fill();

	  /*for (int ipt = 0; ipt < PTBIN; ipt++)
            {
	      if ((Dpt[j] >= min_pTbin[ipt]) && (Dpt[j] < max_pTbin[ipt]))
                {
		  TreeS[ipt]->Fill();
		  h_binning->Fill(1, Dpt[j]);
                }
		}*/
        }//--track loop
    }//--event loop
    
    /*fout->cd();
    for (int iout = 0; iout < PTBIN; iout++)
      {
        fout->cd();
        TreeS[iout]->Write();
      }
    
    fout->cd();
    h_binning->Write();
    fout->Close();
    */

    fout->cd();
    for(Int_t iout = 0; iout < PTBIN; iout++){
      TreeS[iout]->Write();
    }
    fout->Close();
    
    auto stop = high_resolution_clock::now();
    auto duration = duration_cast<seconds>(stop - start);
    cout << duration.count() << " seconds taken for the code." << endl;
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

      makeTreeS_MC(inputfile, itxtout, outfile);
    }
  return 0;
}
