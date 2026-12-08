#include "TF1.h"
#include "TFile.h"
#include "TH1.h"
#include "TRandom3.h"
#include "TTree.h"
#include "TSystem.h"
#include "TMath.h"
#include <iostream>

using namespace std;

// RUTHLESS MEMORY ALLOCATION
// 10,000 is enough for MeanMult=600. Increase to 60,000 for full PbPb stats.
const Int_t maxnh = 10000; 
Int_t b_n;
Float_t b_massg[maxnh];

void proSTEGv2_mass_only(TString outFileName, int jobID)
{
// ============================================================
// GENERATOR MANDATE - Turn #549
// ============================================================
int    tot_num      = 1;       // RUTHLESS: One experiment per job.
double MeanMult     = 40000;   // Realistic PbPb density (5.36 TeV).
double RMSMult      = 1500;    // Realistic fluctuation.
int    nSignalEmbed = 2500;    // The TRUTH.
const double M0_LC  = 2.28646;  
    
    TFile f(outFileName, "RECREATE");
    TTree *tree = new TTree("tree", "Mass only tree for fit validation");
    
    tree->Branch("n", &b_n, "n/I");
    tree->Branch("massg", b_massg, "massg[n]/F");

    // --- 2. MASS SHAPES ---
    // Triple Gaussian Signal
    TF1 *MassDistr = new TF1("MassDistr",
        "[6] * ( [0] * TMath::Gaus(x, [1], [2], 1) + [3] * TMath::Gaus(x, [1], [4], 1) + (1-[0]-[3]) * TMath::Gaus(x, [1], [5], 1) )",
        2.1, 2.5);
    MassDistr->SetParameters(0.75, 2.2865, 0.006, 0.20, 0.012, 0.030, 1.0);
    
    // Background (Chebyshev 3rd Order)
    TF1 *BkgMassDistr = new TF1("BkgMassDistr", "cheb3", 2.1, 2.5);
    BkgMassDistr->SetParameters(1.0, -0.2, 0.05, -0.01);

    // SEEDING
    TRandom3 *rnd = new TRandom3(time(0) + gSystem->GetPid() + jobID*1000); 

    cout << ">>> Starting Mass Generation for " << tot_num << " events..." << endl;

    for(int i=0; i<tot_num; i++) {
        int n_count = 0;
        
        // --- PART A: SIGNAL (Poisson Fluctuation) ---
        int nSigFluct = rnd->Poisson(nSignalEmbed); 
        for(int s=0; s < nSigFluct; s++) {
            if(n_count >= maxnh) break;
            b_massg[n_count] = MassDistr->GetRandom(); 
            n_count++;
        }
        
        // --- PART B: BACKGROUND ---
        int nBkg = (Int_t)rnd->Gaus(MeanMult, RMSMult);
        for(int j=0; j < nBkg; j++){
            if(n_count >= maxnh) break;
            b_massg[n_count] = BkgMassDistr->GetRandom();
            n_count++;
        }
        
        b_n = n_count;
        tree->Fill();
    } 

    tree->Write("", TObject::kOverwrite);
    f.Close();
    cout << ">>> Finished. Total events: " << tot_num << " | File: " << outFileName << endl;
}