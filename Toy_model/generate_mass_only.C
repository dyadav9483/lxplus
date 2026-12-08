#include "TF1.h"
#include "TFile.h"
#include "TH1D.h"
#include "TRandom3.h"
#include "TMath.h"
#include <iostream>

void generate_mass_only(TString outFileName = "MassToy.root", int jobID = 0)
{
    // 1. CONFIGURATION
    int nSignalTruth = 2500;   // The yield we want to extract
    int nBkgTruth    = 40000;  // The background level
    
    TFile *f = new TFile(outFileName, "RECREATE");
    // 80 bins from 2.1 to 2.5 GeV (5 MeV per bin)
    TH1D *hMass = new TH1D("hMass", "#Lambda_{c} Mass Distribution;m (GeV);Entries", 80, 2.1, 2.5);
    hMass->Sumw2();

    // 2. SIGNAL MODEL (Triple Gaussian)
    // [0]=Frac1, [1]=Mean, [2]=Sigma1, [3]=Frac2, [4]=Sigma2, [5]=Sigma3
    TF1 *fSig = new TF1("fSig", 
        "[0]*TMath::Gaus(x,[1],[2],1) + [3]*TMath::Gaus(x,[1],[4],1) + (1-[0]-[3])*TMath::Gaus(x,[1],[5],1)", 
        2.1, 2.5);
    fSig->SetParameters(0.75, 2.2865, 0.006, 0.20, 0.012, 0.030);

    // 3. BACKGROUND MODEL (3rd Order Chebyshev)
    TF1 *fBkg = new TF1("fBkg", "cheb3", 2.1, 2.5);
    fBkg->SetParameters(1.0, -0.2, 0.05, -0.01);

    // 4. RANDOM GENERATION
    TRandom3 *rnd = new TRandom3(jobID + time(0));

    // Fill Signal with Poisson Fluctuation
    int nSig = rnd->Poisson(nSignalTruth);
    for(int i=0; i<nSig; i++) {
        hMass->Fill(fSig->GetRandom());
    }

    // Fill Background
    int nBkg = rnd->Poisson(nBkgTruth);
    for(int i=0; i<nBkg; i++) {
        hMass->Fill(fBkg->GetRandom());
    }

    // 5. SAVE AND EXIT
    hMass->Write();
    f->Close();
    
    std::cout << ">>> Generated Mass Histogram with " << nSig << " signal events." << endl;
    std::cout << ">>> File saved as: " << outFileName << endl;
}