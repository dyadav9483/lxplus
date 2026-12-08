#include <iostream>
#include <cstdlib>
#include <fstream>
#include <string>
#include <vector>

#include "TFile.h"
#include "TTree.h"
#include "TString.h"
#include "TH1D.h"
#include "TMath.h"
#include "TSystem.h"

using namespace std;

void getDaughterKinematics(TString input_file, int itxtoutFile, TString out_dir) {

    // --- 0. DIRECTORY & FILE SETUP ---
    if (gSystem->AccessPathName(out_dir)) gSystem->mkdir(out_dir, true);
    TString outFileName = Form("%s/DaughterKinematics_%d.root", out_dir.Data(), itxtoutFile);
    
    // --- 1. HISTOGRAM DEFINITIONS ---
    // Gen immediate daughters (Gdau)
    TH1D *h_Gdau1pt = new TH1D("h_Gdau1pt", "Gen Immediate Dau 1 Pt;p_{T} (GeV/c);Entries", 100, 0, 45);
    TH1D *h_Gdau2pt = new TH1D("h_Gdau2pt", "Gen Immediate Dau 2 Pt;p_{T} (GeV/c);Entries", 100, 0, 45);
    TH1D *h_Gdau3pt = new TH1D("h_Gdau3pt", "Gen Immediate Dau 3 Pt;p_{T} (GeV/c);Entries", 100, 0, 45);
    TH1D *h_Gdau1eta = new TH1D("h_Gdau1eta", "Gen Immediate Dau 1 Eta;#eta;Entries", 60, -1.5, 1.5);
    TH1D *h_Gdau2eta = new TH1D("h_Gdau2eta", "Gen Immediate Dau 2 Eta;#eta;Entries", 60, -1.5, 1.5);
    TH1D *h_Gdau3eta = new TH1D("h_Gdau3eta", "Gen Immediate Dau 3 Eta;#eta;Entries", 60, -1.5, 1.5);

    // Gen final-state tracks (Gtk)
    TH1D *h_Gtk1pt = new TH1D("h_Gtk1pt", "Gen Final Track 1 Pt;p_{T} (GeV/c);Entries", 100, 0, 45);
    TH1D *h_Gtk2pt = new TH1D("h_Gtk2pt", "Gen Final Track 2 Pt;p_{T} (GeV/c);Entries", 100, 0, 45);
    TH1D *h_Gtk3pt = new TH1D("h_Gtk3pt", "Gen Final Track 3 Pt;p_{T} (GeV/c);Entries", 100, 0, 45);
    TH1D *h_Gtk1eta = new TH1D("h_Gtk1eta", "Gen Final Track 1 Eta;#eta;Entries", 60, -1.5, 1.5);
    TH1D *h_Gtk2eta = new TH1D("h_Gtk2eta", "Gen Final Track 2 Eta;#eta;Entries", 60, -1.5, 1.5);
    TH1D *h_Gtk3eta = new TH1D("h_Gtk3eta", "Gen Final Track 3 Eta;#eta;Entries", 60, -1.5, 1.5);

    // Reco tracks (Dtrk)
    TH1D *h_Dtrk1Pt = new TH1D("h_Dtrk1Pt", "Reco Track 1 Pt;p_{T} (GeV/c);Entries", 100, 0, 45);
    TH1D *h_Dtrk2Pt = new TH1D("h_Dtrk2Pt", "Reco Track 2 Pt;p_{T} (GeV/c);Entries", 100, 0, 45);
    TH1D *h_Dtrk3Pt = new TH1D("h_Dtrk3Pt", "Reco Track 3 Pt;p_{T} (GeV/c);Entries", 100, 0, 45);
    TH1D *h_Dtrk1Eta = new TH1D("h_Dtrk1Eta", "Reco Track 1 Eta;#eta;Entries", 60, -1.5, 1.5);
    TH1D *h_Dtrk2Eta = new TH1D("h_Dtrk2Eta", "Reco Track 2 Eta;#eta;Entries", 60, -1.5, 1.5);
    TH1D *h_Dtrk3Eta = new TH1D("h_Dtrk3Eta", "Reco Track 3 Eta;#eta;Entries", 60, -1.5, 1.5);

    // --- 2. FILE LIST PROCESSING ---
    ifstream fpr(input_file.Data());
    string rootFile;
    if (!fpr.is_open()) { cout << "Cannot open " << input_file << endl; return; }

    while (getline(fpr, rootFile)) {
        if (rootFile.empty()) continue;
        cout << "--> Processing File: " << rootFile << endl;

        TFile *f_in = TFile::Open(rootFile.c_str());
        if (!f_in || f_in->IsZombie()) { cout << "Skipping bad file." << endl; continue; }

        TTree *tree = (TTree*)f_in->Get("Dfinder/ntLambdaCtopkpi");
        TTree *tree_gen = (TTree*)f_in->Get("Dfinder/ntGen");
        if (!tree || !tree_gen) { f_in->Close(); continue; }

        // --- 3. BRANCH SETTINGS ---
        const Int_t MAX = 30000;
        Int_t Dsize, Gsize, centrality;
        Int_t GpdgId[MAX], GisSignal[MAX], Dgen[MAX];
        Float_t Gdau1pt[MAX], Gdau2pt[MAX], Gdau3pt[MAX], Gdau1eta[MAX], Gdau2eta[MAX], Gdau3eta[MAX];
        Float_t Gtk1pt[MAX], Gtk2pt[MAX], Gtk3pt[MAX], Gtk1eta[MAX], Gtk2eta[MAX], Gtk3eta[MAX];
        Float_t Dtrk1Pt[MAX], Dtrk2Pt[MAX], Dtrk3Pt[MAX], Dtrk1Eta[MAX], Dtrk2Eta[MAX], Dtrk3Eta[MAX];
        Float_t Gy[MAX], Dpt[MAX], Dy[MAX];

        tree->SetBranchAddress("Dsize", &Dsize);
        tree->SetBranchAddress("centrality", &centrality);
        tree->SetBranchAddress("Dgen", Dgen);
        tree->SetBranchAddress("Dtrk1Pt", Dtrk1Pt);
        tree->SetBranchAddress("Dtrk2Pt", Dtrk2Pt);
        tree->SetBranchAddress("Dtrk3Pt", Dtrk3Pt);
        tree->SetBranchAddress("Dtrk1Eta", Dtrk1Eta);
        tree->SetBranchAddress("Dtrk2Eta", Dtrk2Eta);
        tree->SetBranchAddress("Dtrk3Eta", Dtrk3Eta);
        tree->SetBranchAddress("Dpt", Dpt);
        tree->SetBranchAddress("Dy", Dy);

        tree_gen->SetBranchAddress("Gsize", &Gsize);
        tree_gen->SetBranchAddress("GpdgId", GpdgId);
        tree_gen->SetBranchAddress("GisSignal", GisSignal);
        tree_gen->SetBranchAddress("Gdau1pt", Gdau1pt);
        tree_gen->SetBranchAddress("Gdau2pt", Gdau2pt);
        tree_gen->SetBranchAddress("Gdau3pt", Gdau3pt);
        tree_gen->SetBranchAddress("Gdau1eta", Gdau1eta);
        tree_gen->SetBranchAddress("Gdau2eta", Gdau2eta);
        tree_gen->SetBranchAddress("Gdau3eta", Gdau3eta);
        tree_gen->SetBranchAddress("Gtk1pt", Gtk1pt);
        tree_gen->SetBranchAddress("Gtk2pt", Gtk2pt);
        tree_gen->SetBranchAddress("Gtk3pt", Gtk3pt);
        tree_gen->SetBranchAddress("Gtk1eta", Gtk1eta);
        tree_gen->SetBranchAddress("Gtk2eta", Gtk2eta);
        tree_gen->SetBranchAddress("Gtk3eta", Gtk3eta);
        tree_gen->SetBranchAddress("Gy", Gy);

        // --- 4. EVENT LOOP ---
        Long64_t nentries = tree->GetEntries();
        for (Long64_t i = 0; i < nentries; i++) {
            tree->GetEntry(i);
            tree_gen->GetEntry(i);

            if (centrality < 60 || centrality >= 100) continue;

            for (int j = 0; j < Gsize; j++) {
                if (abs(GpdgId[j]) != 4122 || GisSignal[j] < 15 || GisSignal[j] > 16) continue;
                if (fabs(Gy[j]) > 1.0) continue;

                h_Gdau1pt->Fill(Gdau1pt[j]); h_Gdau2pt->Fill(Gdau2pt[j]); h_Gdau3pt->Fill(Gdau3pt[j]);
                h_Gdau1eta->Fill(Gdau1eta[j]); h_Gdau2eta->Fill(Gdau2eta[j]); h_Gdau3eta->Fill(Gdau3eta[j]);
                h_Gtk1pt->Fill(Gtk1pt[j]); h_Gtk2pt->Fill(Gtk2pt[j]); h_Gtk3pt->Fill(Gtk3pt[j]);
                h_Gtk1eta->Fill(Gtk1eta[j]); h_Gtk2eta->Fill(Gtk2eta[j]); h_Gtk3eta->Fill(Gtk3eta[j]);
            }

            for (int j = 0; j < Dsize; j++) {
                if (Dgen[j] != 23333 || fabs(Dy[j]) > 1.0) continue;
                if (Dpt[j] < 4.0 || Dpt[j] >= 40.0) continue;

                h_Dtrk1Pt->Fill(Dtrk1Pt[j]); h_Dtrk2Pt->Fill(Dtrk2Pt[j]); h_Dtrk3Pt->Fill(Dtrk3Pt[j]);
                h_Dtrk1Eta->Fill(Dtrk1Eta[j]); h_Dtrk2Eta->Fill(Dtrk2Eta[j]); h_Dtrk3Eta->Fill(Dtrk3Eta[j]);
            }
        }
        f_in->Close();
    }

    // --- 5. SAVE ---
    TFile *f_out = new TFile(outFileName, "RECREATE");
    TDirectory *dGen = f_out->mkdir("GenDaughters"); dGen->cd();
    h_Gdau1pt->Write(); h_Gdau2pt->Write(); h_Gdau3pt->Write();
    h_Gdau1eta->Write(); h_Gdau2eta->Write(); h_Gdau3eta->Write();
    h_Gtk1pt->Write(); h_Gtk2pt->Write(); h_Gtk3pt->Write();
    h_Gtk1eta->Write(); h_Gtk2eta->Write(); h_Gtk3eta->Write();

    TDirectory *dReco = f_out->mkdir("RecoDaughters"); dReco->cd();
    h_Dtrk1Pt->Write(); h_Dtrk2Pt->Write(); h_Dtrk3Pt->Write();
    h_Dtrk1Eta->Write(); h_Dtrk2Eta->Write(); h_Dtrk3Eta->Write();

    f_out->Close();
    cout << "Finished! File: " << outFileName << endl;
}

int main(int argc, char **argv) {
    if(argc == 4) getDaughterKinematics(argv[1], atoi(argv[2]), argv[3]);
    else cout << "./test.out list.txt 1 output_folder" << endl;
    return 0;
}
