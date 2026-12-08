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
using namespace std;
#define PI2 2.0*3.141592653589793
 
const Int_t maxnh = 2000;
Int_t b_npg, b_n, n;
Float_t b_ptg[maxnh], b_etag[maxnh], b_phig[maxnh];
Float_t b_phirg;
//void proSTEGv2()
void proSTEGv2_run()
{

  int tot_num=500;  // number of events
  double MeanMult=1500; // number of particle per event
  double RMSMult=200;

  // Corrected block for TFile and TTree initialization
// The placeholder __OUTPUTFILE__ will be replaced by sed in your .sh script
TFile f("__OUTPUTFILE__", "RECREATE", "ROOT file with histograms & tree");

// Standard TTree and Branch definitions
TTree *tree = new TTree("tree", "Event tree with a few branches");
tree->Branch("n", &b_n, "n/I");                // Number of particles
tree->Branch("ptg", b_ptg, "ptg[n]/F");        // Transverse momentum
tree->Branch("etag", b_etag, "etag[n]/F");     // Pseudo-rapidity
tree->Branch("phig", b_phig, "phig[n]/F");     // Azimuthal angle
tree->Branch("phirg", &b_phirg, "phirg/F");    // Reaction Plane angle
  
  TF1 *EtaDistr = new TF1("EtaDistr","exp(-(x-2.1)^2/6.3)+exp(-(x+2.1)^2/6.3)",-2.4,2.4);
  TF1 *PhiDistr = new TF1("PhiDistr","1+2*[0]*cos(2*x)+2*[1]*cos(3*x)",0,PI2);

  //TF1 *PtDistr  = new TF1("PtDistr","exp (-(x/.40))+0.0015*exp (-(x/1.5))", 0.2,10);
 // TF1 *PtDistr  = new TF1("PtDistr","exp (-(x/0.90))+0.15*exp (-(x/15))", 0.2,20);
 TF1 *PtDistr  = new TF1("PtDistr","exp (-(x/0.50))+0.75*exp (-(x/90))", 0.2,20);

  TF1 *V2vsPt = new TF1("V2vsPt","((x/3.4)^1.8/(1+(x/3)^1.8))*(.00005+(1/x)^0.8)",0.2,20); 

TH1D *h = new TH1D("","",2000,0.,20.0);

/*TCanvas *can1 = new TCanvas("","can1",15,15,1050,800);
EtaDistr->Draw();
TCanvas *can2 = new TCanvas("","can2",15,15,1050,800);
PhiDistr->Draw();
TCanvas *can3 = new TCanvas("","can3",15,15,1050,800);
PtDistr->Draw();
TCanvas *can4 = new TCanvas("","can4",15,15,1050,800);
V2vsPt->Draw();

  TRandom3 *rnd;
  rnd = new TRandom3(0);
  
  double myphi, mypt, myeta;
  double v2, Psi;*/  

 //TRandom3 rnd(0); // Initialize once with a seed based on system time
 TRandom3 *rnd = new TRandom3(time(0) + gSystem->GetPid());
 double myphi, mypt, myeta, v2, Psi;
 
 for(int i=0; i<tot_num; i++){ 
   //cout<< i<<"th event"<<endl;
   //Psi = rnd.Uniform(0.0,PI2);
   Psi = rnd->Uniform(0.0, PI2);
   //Psi = 0;
    b_phirg = Psi;
    b_npg = rnd->Gaus(MeanMult, RMSMult);
    //b_npg = rnd.Gaus(MeanMult,RMSMult); 
    n = 0;
  //cout<<"mult:"<<b_npg<<endl;
    for(int j=0; j<b_npg;j++ ){
     
      mypt = PtDistr->GetRandom();
      myeta =  EtaDistr->GetRandom();
      v2=V2vsPt->Eval(mypt);
      //cout<<mypt<<", ";
      b_etag[n] = myeta;
      b_ptg[n]  = mypt;
      //h->Fill(mypt);
      //PhiDistr->SetParameters(0.0,0.0);
      PhiDistr->SetParameters(v2,0.0);
      
      myphi = PhiDistr->GetRandom(); // randon selection dn/dphi
      myphi = myphi+Psi;
      if (myphi>PI2) myphi=myphi-PI2; // in the range of: 0 - 2*Pi      

      b_phig[n] = myphi; // save angle in lab frame
         
      n++;
      
    } // End of loop over particles
 
    if (i%1000 == 0) cout << i << " " << "events processed" << endl;

    b_n = n;
    tree->Fill();
  } // End of loop over events
 // TCanvas *can5 = new TCanvas("","can5",15,15,1050,800);
  //h->Draw("E");
  cout << "writing tree" << endl;
  tree->Write();
  cout << "writing to file" << endl;
  f.Write();
  cout << "closing file" << endl;
  f.Close();
  cout << "THE END" << endl;
}

