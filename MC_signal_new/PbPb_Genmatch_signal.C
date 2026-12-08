#include <iostream>
#include <cstdlib>
#include <fstream>
#include <map>
#include <string>
#include <chrono>
#include <ctime>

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
#include "TMath.h"

#include "TMVA/Tools.h"
#include "TMVA/Reader.h"

using namespace std;
using namespace TMVA;
using namespace std::chrono;

void PbPb_Genmatch_signal(TString input_file, int itxtoutFile, TString out_file) {

    const char* date = "11July";
    std::string outfilename = Form("%s/Hist_MC_genmatched_%s_%d_new_MC_23333", out_file.Data(), date, itxtoutFile);  //Output file name

    const Int_t MAX = 80000;

    const Int_t N_PTBIN = 7;//7
    Double_t min_pTbin[N_PTBIN] = {2.0,4.0,6.0,8.0,10.0,15.0,25.0}; //6.0,8.0,10.0,12.5,15.0,25.0,30.0
    Double_t max_pTbin[N_PTBIN] = {4.0,6.0,8.0,10.0,15.0,25.0,40.0 };//8.0,10.0,12.5,15.0,25.0,30.0,40.0
    Double_t ptbinning[N_PTBIN + 1] = {2.0, 4.0,6.0,8.0,10.0,15.0,25.0,40.0 };//6.0,8.0, 10.0, 12.5, 15.0, 25.0, 30.0, 40.0
    const char *ptlabel[N_PTBIN] = {"pT2to4","pT4to6","pT6to8", "pT8to10","pT10to15","pT15to25","pT25to40" };//"pT6to8", "pT8to10", "pT10to12p5", "pT12p5to15", "pT15to25", "pT25to30", "pT30to40
    const char*pt[N_PTBIN+1] = {"2 < p_{T} < 4 GeV/c","4 < p_{T} < 6 GeV/c","6 < p_{T} < 8 GeV/c", "8 < p_{T} < 10 GeV/c","10 < p_{T} < 15 GeV/c","15 < p_{T} < 25 GeV/c " ,"25 < p_{T} < 40 GeV/c "}; 
    
    TH1F* h_dmass[N_PTBIN];

    for (int ipt = 0; ipt < N_PTBIN; ipt++) {
        h_dmass[ipt] = new TH1F(Form("Dmass_%s", ptlabel[ipt]), Form("Dmass_%s", ptlabel[ipt]), 160, 2.1, 2.5);
    }

    TH2D* h_binning = new TH2D("h_binning", "", N_PTBIN, ptbinning, N_PTBIN, ptbinning);

    auto start = high_resolution_clock::now();

    ifstream fpr(Form("%s", input_file.Data()), ios::in);

    if (!fpr.is_open()) {
        cout<< "List of input files not found!" << endl;
        return;
    }

    std::vector<TString> file_name_vector;
    string file_chain;
    while (getline(fpr, file_chain)) {
        file_name_vector.push_back(file_chain);
    }

    TChain* tree = new TChain("Dfinder/ntLambdaCtopkpi");
    for (const auto& filename : file_name_vector) {
        cout << "Adding file:--- " << filename << "--- to the chains" << endl;
        tree->Add(filename);
    }

    // Define the variables
    Int_t Dsize;
    Int_t Dgen[MAX];
    Float_t Dmass[MAX], Dpt[MAX], Dalpha[MAX], DsvpvDistance[MAX], DsvpvDisErr[MAX], Dchi2cl[MAX], Deta[MAX], Dy[MAX];
    Float_t Dtrk1Eta[MAX], Dtrk2Eta[MAX], Dtrk3Eta[MAX];

    // Define the branches
    tree->SetBranchAddress("Dsize", &Dsize);
    tree->SetBranchAddress("Dmass", &Dmass);
    tree->SetBranchAddress("Dpt", &Dpt);
    tree->SetBranchAddress("Deta", &Deta);
    tree->SetBranchAddress("Dy", &Dy);
    tree->SetBranchAddress("Dalpha", &Dalpha);
    tree->SetBranchAddress("DsvpvDistance", &DsvpvDistance);
    tree->SetBranchAddress("DsvpvDisErr", &DsvpvDisErr);
    tree->SetBranchAddress("Dchi2cl", &Dchi2cl);
    tree->SetBranchAddress("Dgen", &Dgen);
    tree->SetBranchAddress("Dtrk1Eta", &Dtrk1Eta);
    tree->SetBranchAddress("Dtrk2Eta", &Dtrk2Eta);
    tree->SetBranchAddress("Dtrk3Eta", &Dtrk3Eta);

    // Set some specific branches
    tree->SetBranchStatus("*", 0);
    for (const auto& p : { "Dsize", "Dmass", "Dpt", "Dalpha", "DsvpvDistance", "DsvpvDisErr", "Dchi2cl", "Dgen", "Deta", "Dy", "Dtrk1Eta", "Dtrk2Eta", "Dtrk3Eta" }) {
        tree->SetBranchStatus(p, 1);
    }

    // Get entries from the tree
    Int_t nevent = tree->GetEntries();
    //cout << "Events=" << nevent << endl;

    // Event loop
    for (int ievt = 0; ievt < nevent; ievt++) {

      tree->GetEntry(ievt);

      if (ievt >= 2000)
	{
	  cout<<"The entries reach on the 2000 = "<<ievt<<endl;
	  continue;
	}
      
      //cout << "After cut Events=" << tree->GetEntry(ievt) << endl;
      if (ievt % 1000 == 0)
            printf("current entry of event loop = %d out of %d : %.3f %%\n", ievt, nevent, (Double_t)ievt / nevent * 100);

        int np = Dsize;
        // Particle loop
        for (int j = 0; j < np; j++) {
	  //cout<<Dgen[j]<<endl;
	  //if(Dgen[j] == 0) continue;
	  Int_t ipt = (h_binning->GetYaxis()->FindBin(Dpt[j])) - 1;
	  //if (Dgen[j] == 23333 || Dgen[j] == 23344) {
	  //cout<<"Dgen == " <<Dgen[j]<<endl;
	  //}
	  if (Dgen[j] != 23333) continue;
	  cout<<Dgen[j]<<endl;
	  //cout<<Dgen[j]<<endl;
	  if (TMath::Abs(Dy[j]) > 1.0) continue;
	  if (TMath::Abs(Dtrk1Eta[j]) > 1.2) continue;
	  if (TMath::Abs(Dtrk2Eta[j]) > 1.2) continue;
	  if (TMath::Abs(Dtrk3Eta[j]) > 1.2) continue;
	  
	  // Check for division by zero first
	  if (DsvpvDisErr[j] == 0) continue;
	  
	  if (DsvpvDisErr[j] == 0) continue;
          if (TMath::Log10(DsvpvDistance[j] / DsvpvDisErr[j]) < 0.429) continue;
          if (Dalpha[j] > 0.356) continue;
	  

	  if (Dpt[j] > max_pTbin[N_PTBIN - 1] || Dpt[j] < min_pTbin[0]) continue;
	  
	  //Int_t ipt = (h_binning->GetYaxis()->FindBin(Dpt[j])) - 1;
	  h_dmass[ipt]->Fill(Dmass[j]);
        }
    }
    
    delete tree;

    TFile* fout = new TFile(Form("%s.root", outfilename.c_str()), "recreate");
    fout->cd();

    for (int ipt = 0; ipt < N_PTBIN; ipt++) {
        h_dmass[ipt]->Write();
    }
    fout->Write();
    fout->Close();

    auto stop = high_resolution_clock::now();
    auto duration = duration_cast<minutes>(stop - start);
    cout << "Total time taken: " << duration.count() << " minutes" << endl;
}

int main(int argc, char **argv)
{
    using namespace std;

    TString inputfile;
    int itxtout;
    TString outfile;

    if (argc == 1)
    {
        std::cout << "You did not pass any argument to the code other than the program name" << std::endl;
        std::cout << "You need to pass 4 arguments including the program name" << std::endl;
        return 1;
    }

    if (argc >= 1 && argc <= 3)
    {
        std::cout << "Only " << argc << " arguments you have given including the program name" << std::endl;
        std::cout << "You need to pass 4 arguments including the program name" << std::endl;
        return 1;
    }

    if (argc == 4)
    {
        std::cout << std::endl;
        std::cout << "You have given 4 arguments including the program name; Your program will run" << std::endl;
        std::cout << std::endl;

        inputfile = argv[1];
        itxtout = atoi(argv[2]);
        outfile = argv[3];

        PbPb_Genmatch_signal(inputfile, itxtout, outfile);
    }
    return 0;
}
