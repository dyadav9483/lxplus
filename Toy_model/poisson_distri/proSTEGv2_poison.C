#include "TF1.h"
#include "TFile.h"
#include "TH1.h"
#include "TH2.h"
#include "TH1F.h"
#include "TProfile.h"
#include "TRandom3.h"
#include "TTree.h"
#include <iostream>
#include <fstream>
#include <stdlib.h>
#include "TSystem.h"


#define PI2 2.0*3.141592653589793
using namespace std; 
const Int_t maxnh = 5000;
Int_t b_npg, b_n, n;
Float_t b_ptg[maxnh], b_etag[maxnh], b_phig[maxnh];
Float_t b_phirg;
Float_t b_massg[maxnh];
//void proSTEGv2()
void proSTEGv2_poison(TString outFileName, int jobID)
{
  
  //int tot_num=2000;  // number of events
  //double MeanMult=200; // number of particle per event
  //double RMSMult=20;
  //int nSignalEmbed = 20;

  int tot_num = 1;    // Total events per job
  double MeanMult = 40000;   // Higher multiplicity for better Q-vector resolution
  double RMSMult = 1500;     // Wider centrality fluctuation
  int nSignalEmbed = 2500;
  const double M0_LC = 2.28646;
  // Corrected block for TFile and TTree initialization
  // The placeholder __OUTPUTFILE__ will be replaced by sed in your .sh script

  //TString outFileName = Form("ToyResult_Job%d.root", jobID);
  
  //TFile f(outFileName, "RECREATE", "Toy MC for Lambda_c v2 analysis");
  TFile f(outFileName, "RECREATE", "Toy MC for Lambda_c v2 analysis");
  TTree *tree = new TTree("tree", "Event tree");
  // Standard TTree and Branch definitions
  
  tree->Branch("n", &b_n, "n/I");                // Number of particles
  tree->Branch("ptg", b_ptg, "ptg[n]/F");        // Transverse momentum
  tree->Branch("etag", b_etag, "etag[n]/F");     // Pseudo-rapidity
  tree->Branch("phig", b_phig, "phig[n]/F");     // Azimuthal angle
  tree->Branch("phirg", &b_phirg, "phirg/F");    // Reaction Plane angle
  tree->Branch("massg", b_massg, "massg[n]/F");
  TF1 *EtaDistr = new TF1("EtaDistr","exp(-(x-2.1)^2/6.3)+exp(-(x+2.1)^2/6.3)",-5,5);
  TF1 *PhiDistr = new TF1("PhiDistr","1+2*[0]*cos(2*x)",0,PI2);
  
  //TF1 *PtDistr  = new TF1("PtDistr","exp (-(x/.40))+0.0015*exp (-(x/1.5))", 0.2,10);
  // TF1 *PtDistr  = new TF1("PtDistr","exp (-(x/0.90))+0.15*exp (-(x/15))", 0.2,20);
  TF1 *PtDistr  = new TF1("PtDistr","exp (-(x/0.50))+0.75*exp (-(x/90))", 8,10);
  
  TF1 *V2vsPt = new TF1("V2vsPt","((x/3.4)^1.8/(1+(x/3)^1.8))*(.00005+(1/x)^0.8)",0.2,20); 
  
  TH1D *h = new TH1D("","",2000,0.,20.0);
  // Add this before the event loop
  // Parameters: [0]=Norm, [1]=Mean, [2]=Sigma1, [3]=Frac2, [4]=Sigma2, [5]=Frac3, [6]=Sigma3
  TF1 *MassDistr = new TF1("MassDistr",
        "[0]*( [1]*exp(-0.5*((x-[2])/([3]*(1+[7])))^2) + [4]*exp(-0.5*((x-[2])/([5]*(1+[7])))^2) + (1-[1]-[4])*exp(-0.5*((x-[2])/([6]*(1+[7])))^2) )",
        2.1, 2.5);
  
  // Setting realistic CMS-like resolution parameters (in GeV)
  // Mapping: [0]=Norm, [1]=Mean, [2]=Sigma1, [3]=Frac1, [4]=Frac2, [5]=Sigma2, [6]=Sigma3
// I have reduced the Sigmas by a factor of ~3-4 to make it sharp.

MassDistr->SetParameters(
    1.0,      // [0] Norm
    0.75,     // [1] Fraction 1 (Core)
    2.2865,   // [2] Mean Mass
    0.006,    // [3] Sigma 1 (Set to 6 MeV - very sharp core)
    0.20,     // [4] Fraction 2 (Mid)
    0.012,    // [5] Sigma 2 (Set to 12 MeV - realistic tracker)
    0.030,    // [6] Sigma 3 (Set to 30 MeV - broad tails)
    0.0       // [7] Scale factor (Keep at 0)
);
  
  
  TF1 *BkgMassDistr = new TF1("BkgMassDistr", "cheb3", 2.1, 2.5);
  BkgMassDistr->SetParameters(500, -200, 50, -10);
  TF1 *fMT = new TF1("fMT", "x * exp(-x/[0])", 2.286, 60.0); 
  fMT->SetParameter(0, 0.4); // T = 400 MeV
    
TRandom3 *rnd = new TRandom3(time(0) + gSystem->GetPid() + jobID*1000);  double myphi, mypt, myeta, v2, Psi,mymass;
  /*  
  for(int i=0; i<tot_num; i++){
    Psi = rnd->Uniform(0.0, PI2);
    b_phirg = Psi;
    n = 0; 

    // --- 1. THE SIGNAL LAMBDA_C ---
    
    b_etag[n]  = EtaDistr->GetRandom();
    b_massg[n] = MassDistr->GetRandom(); // Triple Gaussian Peak
    
    b_ptg[n]   = PtDistr->GetRandom();
    
    double sig_phi = PhiDistr->GetRandom() + Psi;
    if (sig_phi > PI2) sig_phi -= PI2;
    b_phig[n] = sig_phi;
    PhiDistr->SetParameters(0.07, 0.0);
    n++; 
  */

  for(int i=0; i<tot_num; i++) {
    double Psi = rnd->Uniform(0, PI2);
    b_phirg = Psi;
    n = 0;
    
    // 1. SIGNAL LOOP: Apply Poisson Fluctuation!
    int nSigFluct = rnd->Poisson(nSignalEmbed); 
    for(int s=0; s < nSigFluct; s++) {
      b_etag[n]  = EtaDistr->GetRandom();
      b_massg[n] = MassDistr->GetRandom(); 
      b_ptg[n]   = PtDistr->GetRandom(); 
      
      PhiDistr->SetParameter(0, 0.17); // Signal v2 = 0.17
      myphi = PhiDistr->GetRandom() + Psi;
      if (myphi > PI2) myphi -= PI2;
      
      b_phig[n] = myphi;
      n++;
    }
    
    // 2. BACKGROUND LOOP: Apply Mass-Dependent v2!
    b_npg = (Int_t)rnd->Gaus(MeanMult, RMSMult);
    for(int j=0; j < b_npg; j++){
      if(n >= maxnh) break;
      
      double m_bkg = BkgMassDistr->GetRandom();
      b_massg[n] = m_bkg;
      b_ptg[n]   = PtDistr->GetRandom();
      b_etag[n]  = EtaDistr->GetRandom();
      
      // Make background v2 sloped: v2 = 0.05 + 0.02 * (mass - 2.286)
      double v2_bkg_sloped = 0.05 + 0.02 * (m_bkg - 2.2865);
      PhiDistr->SetParameter(0, v2_bkg_sloped);

      myphi = PhiDistr->GetRandom() + Psi;
      if (myphi > PI2) myphi -= PI2;
      b_phig[n] = myphi;
      n++;
    }
    
    b_n = n;
    tree->Fill();
  } // End of loop over events
  
  // --- Finalizing and Saving ---
    cout << "Saving final tree and cleaning up..." << endl;

    // Use TObject::kOverwrite to ensure only the final version is kept.
    // This deletes any previous "AutoSave" snapshots (cycles) and 
    // saves only the complete tree.
    tree->Write("", TObject::kOverwrite);

    // After writing the tree, you don't need f.Write(). 
    // Closing the file is the final step.
    f.Close();

    cout << "File saved: " << f.GetName() << endl;
    cout << "THE END" << endl;
}

