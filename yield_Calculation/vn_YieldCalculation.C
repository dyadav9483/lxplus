#include<iostream>
#include <TCanvas.h>
#include <TH2F.h>
#include <TMath.h>


using namespace std;


//Define fitting function
Double_t chebyshev(Double_t *x, Double_t *par) {
  return par[0] + par[1]*x[0]+ par[2]*(2*x[0]*x[0]-1);
  //return par[0] + par[1]*x[0]+ par[2]*x[0]*x[0] + par[3]*x[0]*x[0]*x[0];
}

Double_t doubGaus(Double_t *x, Double_t *par) {
  return par[0]*TMath::Exp(-0.5*(((x[0]-par[1])/par[2])*((x[0]-par[1])/par[2])))+ par[3]*TMath::Exp(-0.5*(((x[0]-par[4])/par[5])*((x[0]-par[4])/par[5])));
}

Double_t doubGaus_norm(Double_t *x, Double_t *par) {
  return par[0]*(par[1]*(TMath::Exp(-0.5*(((x[0]-par[2])/(par[3]*(1+par[5])))* ((x[0]-par[2])/(par[3]*(1+par[5]))))))/(sqrt(2*3.14159)*par[3]*(1+par[5])) + (1-par[1])*(TMath::Exp(-0.5*(((x[0]-par[2])/(par[4]*(1+par[5])))* ((x[0]-par[2])/(par[4]*(1+par[5]))))))/(sqrt(2*3.14159)*par[4]*(1+par[5])));
}

Double_t chebyshev_doubGauss(Double_t *x, Double_t *par) {
  return  par[0]*(par[1]*(TMath::Exp(-0.5*(((x[0]-par[2])/(par[3]*(1+par[5])))* ((x[0]-par[2])/(par[3]*(1+par[5]))))))/(sqrt(2*3.14159)*par[3]*(1+par[5])) + (1-par[1])*(TMath::Exp(-0.5*(((x[0]-par[2])/(par[4]*(1+par[5])))* ((x[0]-par[2])/(par[4]*(1+par[5]))))))/(sqrt(2*3.14159)*par[4]*(1+par[5])))+par[6] + par[7]*x[0]+ par[8]*(2*x[0]*x[0]-1);
}




void vn_YieldCalculation(
			 //TFile * file = new TFile ("Hist_QQnVsMass_MB0to19_withoutDCAcut_Jan8_out_combined.root"),
			 //TFile * file = new TFile ("Hist_QQnVsMass_MB0to19_withDCA0p01_Jan17_out_combined.root"),
			 TFile * file = new TFile ("hist_vn_mass_allpt_12nov_all.root"),
			 const char* CENT = "Cent:30-50%",
			 const char  *cent = "cent60to100",
			 const char  *dca = "0to100",
			 bool cent010=false,
			 bool cent1030=false,
			 bool cent3050=true,
			 bool isV2 = true,
			 bool isV3 = false,
			 bool all_canvas = false)
{
  gStyle->SetOptStat(0);
  TH1::StatOverflows(kTRUE);

  Int_t low_pt_bin = 0;
  Int_t high_pt_bin = 7;
  Double_t lowbin_v2 = -6.5;
  Double_t highbin_v2 = 6.5;
  Double_t lowbin_v3 = -6.5;
  Double_t highbin_v3 = 6.5;


  const int pT_bin = 7;
  const char*pt[pT_bin] = {"6 < p_{T} < 8 GeV/c","8 < p_{T} < 10 GeV/c", "10 < p_{T} < 12p5 GeV/c", "12p5 < p_{T} < 15 GeV/c", "15 < p_{T} < 20 GeV/c","20 < p_{T} < 30 GeV/c", "30 < p_{T} < 40 GeV/c"};
  const char*label_pt[pT_bin] = {"pT6to8", "pT8to10", "pT10to12p5", "pT12p5to15", "pT15to20", "pT20to30", "pT30to40"};
    const char*label_y[pT_bin] = {dca, dca, dca, dca, dca, dca, dca};
  const char*label_cent[pT_bin] = {cent,cent,cent,cent,cent, cent, cent};


  const int VN_BIN = 65;
  Double_t vnbinning[VN_BIN+1]={-6.5, -6.3, -6.1, -5.9, -5.7, -5.5, -5.3, -5.1, -4.9, -4.7, -4.5, -4.3, -4.1, -3.9,-3.7,-3.5, -3.3, -3.1,-2.9, -2.7, -2.5, -2.3, -2.1, -1.9, -1.7, -1.5, -1.3, -1.1, -0.9,-0.7, -0.5, -0.3, -0.1, 0.1, 0.3, 0.5, 0.7, 0.9, 1.1, 1.3, 1.5, 1.7, 1.9, 2.1, 2.3, 2.5, 2.7, 2.9, 3.1, 3.3, 3.5, 3.7, 3.9, 4.1, 4.3, 4.5, 4.7, 4.9, 5.1, 5.3, 5.5, 5.7, 5.9, 6.1, 6.3, 6.5};

  //const int VN_BIN = 13;
  //Double_t vnbinning[VN_BIN+1]={-6.5, -5.5, -4.5, -3.5, -2.5, -1.5, -0.5, 0.5, 1.5, 2.5, 3.5, 4.5, 5.5, 6.5};
  

  TCanvas * ccc[pT_bin];  

  Double_t vn_pt[pT_bin];
  TH2D* hist[pT_bin];

  const int nbins_y_vn = 65;
  //const int nbins_y_v3 = 100;
  //const Int_t NBINS = 5;
  Double_t edges[pT_bin+1] = {6.0, 8.0, 10.0 ,12.5 ,15.0, 20.0, 30.0, 40.0};
  
  TH1D * hist_vn_ptwise = new TH1D("vn", "", pT_bin, edges);

  TH1D * yield_vs_ivn[pT_bin];  
  TH1D * hist_vn[pT_bin][nbins_y_vn];
  TH1D * hist_vn_[pT_bin];
  TCanvas * canvas_vn[pT_bin][nbins_y_vn];
  TPad * pad1[pT_bin][nbins_y_vn];
  TPad * pad2[pT_bin][nbins_y_vn];
  TF1 * cheby_gauss[pT_bin][nbins_y_vn];
  TF1 * doubGaus[pT_bin][nbins_y_vn];
  TF1 * cheby[pT_bin][nbins_y_vn];
  TLine* l[pT_bin][nbins_y_vn];

  Double_t BinUpEdge_vn[pT_bin][nbins_y_vn];
  Double_t BinLowEdge_vn[pT_bin][nbins_y_vn];

  Double_t BinWidth[pT_bin][nbins_y_vn];
  Double_t Sig[pT_bin][nbins_y_vn];
  Double_t yield[pT_bin][nbins_y_vn];
  Double_t yield_error[pT_bin][nbins_y_vn];
  Double_t error_var1[pT_bin];
  Double_t error_var2[pT_bin][nbins_y_vn];
  Double_t error_var3[pT_bin];
  Double_t vn_error[pT_bin];
  
  
  std::pair<double, double>fit_range_ds(2.13, 2.45);
  TH1D * Dsmass_pull[pT_bin][nbins_y_vn];
  int fit_lowbin_ds[pT_bin][nbins_y_vn];
  int fit_highbin_ds[pT_bin][nbins_y_vn];
  double bin_upedge_ds[pT_bin][nbins_y_vn];
  double bin_lowedge_ds[pT_bin][nbins_y_vn];
  double bin_center_ds[pT_bin][nbins_y_vn];
  double fits_bincontent_ds[pT_bin][nbins_y_vn];
  double dsmass_bincontent[pT_bin][nbins_y_vn];
  double dsmass_binerror[pT_bin][nbins_y_vn];
  double pull_Ds[pT_bin][nbins_y_vn];
  
  TLatex * tex1[pT_bin][nbins_y_vn];
  TLegend * leg1[pT_bin][nbins_y_vn];

  TH1D* hist_mass[pT_bin];
  //TCanvas * canvas_mass[pT_bin];
  Double_t vn_binwise[pT_bin][nbins_y_vn];
  
  Double_t par1[7];
  Double_t par2[7];
  Double_t par3[7];
  Double_t par4[7];
  Double_t par5[7];
  Double_t par6[7];
  
  if(cent3050){
    const Double_t par1_[pT_bin]={0.076, 0.04589, 0.07984, 0.0089, 0.001293, 0.2189, 0.344};//fraction firstGauss                                                      
    const Double_t par4_[pT_bin]={0.76, 0.06589, 0.02484, 0.0089, 0.001293, 0.02189,0.222};//Frac SecoundGauss                                                           
    const Double_t par2_[pT_bin]={2.285, 2.286, 2.286, 2.286, 2.286, 2.286, 2.286};//mean                                                                                
    const Double_t par3_[pT_bin]={0.0719, 0.02218, 0.04548, 0.001574, 0.006143, 0.0371, 0.0035};//sigma1                                                                 
    const Double_t par5_[pT_bin]={0.01483, 0.0483, 0.0255, 0.00856, 0.008147, 0.0086, 0.0036};//sigma2                                                                   
    const Double_t par6_[pT_bin]={0.01483, 0.02483, 0.0255, 0.00856, 0.008147, 0.0086, 0.0016};//sigma3
    
    std::copy(std::begin(par1_), std::end(par1_), std::begin(par1));   //Clone the elements of par1_ to par1                                                             
    std::copy(std::begin(par2_), std::end(par2_), std::begin(par2));
    std::copy(std::begin(par3_), std::end(par3_), std::begin(par3));
    std::copy(std::begin(par4_), std::end(par4_), std::begin(par4));
    std::copy(std::begin(par5_), std::end(par5_), std::begin(par5));
    std::copy(std::begin(par6_), std::end(par6_), std::begin(par6));

  }  
       
  Int_t low_bin_vn;
  Int_t high_bin_vn;

  double vn_ptwise[pT_bin];
  double vn_error_ptwise[pT_bin];
  double vn_numerator[pT_bin];
  double vn_denominator[pT_bin];
  
  for(Int_t ipt = low_pt_bin; ipt < high_pt_bin; ipt++){
    vn_ptwise[ipt]={0.};
    vn_error_ptwise[ipt]={0.};
    vn_numerator[ipt]={0.};
    vn_denominator[ipt]={0.};

    error_var1[ipt]={0.};
    error_var3[ipt]={0.};

     if(isV2){
      hist[ipt] = (TH2D*)file->Get(Form("hist_Ds_mass_v2_NoEff_%s_%s_%s",label_cent[ipt], label_pt[ipt], label_y[ipt]));
    }
    if(isV3){
      hist[ipt] = (TH2D*)file->Get(Form("hist_Ds_mass_v3_NoEff_%s_%s_%s",label_cent[ipt], label_pt[ipt], label_y[ipt]));
    }
    if(!hist[ipt]){
      cout<<"The histogram is not find"<<endl;
    }
    
    /*    if(isV2){
      hist[ipt] = (TH2D*)file->Get(Form("hist_Ds_mass_v2_%s_%s_%s",label_cent[ipt], label_pt[ipt], label_y[ipt]));
      //hist[ipt]->RebinY(5);
    }
    if(isV3){
      hist[ipt] = (TH2D*)file->Get(Form("hist_Ds_mass_v3_%s_%s_%s",label_cent[ipt], label_pt[ipt], label_y[ipt]));
      //hist[ipt]->RebinY(5);
      }
    if(!hist[ipt])
      {
	cout<<"  "<<hist[ipt]<<"  Hist is not found"<<endl;
	}*/

    hist_vn_[ipt]=hist[ipt]->ProjectionY(Form("hist_y_%d",ipt), 0, -1); // 0-->First bin; -1-->Last bin
    //hist_vn_[ipt]->Rebin(5);
    //hist_vn_[ipt]->Draw();

    //return;
    
    if(isV2){
      low_bin_vn = hist[ipt]->GetYaxis()->FindBin(lowbin_v2); //-6.5
      high_bin_vn = hist[ipt]->GetYaxis()->FindBin(highbin_v2); //+6.5
      std::cout<<"low bin vn="<<low_bin_vn<<"and "<<"high_bin_vn="<<high_bin_vn<<std::endl;
      std::cout<<"****************************************"<<std::endl;
      std::cout<<" v2 is running for" <<"  "<<pt[ipt]<<std::endl;
      std::cout<<"****************************************"<<std::endl;
    }
    if (isV3){
      low_bin_vn = hist[ipt]->GetYaxis()->FindBin(lowbin_v3); //-6.5
      high_bin_vn = hist[ipt]->GetYaxis()->FindBin(highbin_v3); //+6.5
      std::cout<<"****************************************"<<std::endl;
      std::cout<<" v3 is running for" <<"  "<<pt[ipt]<<std::endl;
      std::cout<<"****************************************"<<std::endl;
    }

    /*if(isV2){
      low_bin_vn = hist_vn_[ipt]->FindBin(lowbin_v2); //-6.5
      high_bin_vn = hist_vn_[ipt]->FindBin(highbin_v2); //+6.5
      std::cout<<"low bin vn="<<low_bin_vn<<"and "<<"high_bin_vn="<<high_bin_vn<<std::endl;
      std::cout<<"****************************************"<<std::endl;
      std::cout<<" v2 is running for" <<"  "<<pt[ipt]<<std::endl;
      std::cout<<"****************************************"<<std::endl;
    }
    if (isV3){
      low_bin_vn = hist_vn_[ipt]->FindBin(lowbin_v3); //-6.5
      high_bin_vn = hist_vn_[ipt]->FindBin(highbin_v3); //+6.5
      std::cout<<"****************************************"<<std::endl;
      std::cout<<" v3 is running for" <<"  "<<pt[ipt]<<std::endl;
      std::cout<<"****************************************"<<std::endl;
      }*/




    //return;
    yield_vs_ivn[ipt]=new TH1D(Form("Yield_vs_vn_%d",ipt),Form("Yield_vs_vn_%d",ipt), 65,-6.5, 6.5 );
    //yield_vs_ivn[ipt]=new TH1D(Form("Yield_vs_vn_%d",ipt),Form("Yield_vs_vn_%d",ipt), 13,-6.5, 6.5 );

    for(Int_t i_vn= low_bin_vn; i_vn <= high_bin_vn; i_vn++){

      vn_binwise[ipt][i_vn]={0.0};
      yield[ipt][i_vn]={0.0};

      hist_vn[ipt][i_vn] = hist[ipt]->ProjectionX(Form("hist_x_%d_%d",ipt, i_vn), i_vn, i_vn+1); // X axis = m_inv
      hist_vn[ipt][i_vn]->GetXaxis()->SetRangeUser(2.13,2.45);

      if (hist_vn[ipt][i_vn]->GetBinContent(i_vn) == 0) continue;
      
      if(all_canvas){
	canvas_vn[ipt][i_vn]= new TCanvas(Form("c%d%d", ipt, i_vn),Form("c%d%d", ipt, i_vn), 700, 700);
	canvas_vn[ipt][i_vn]->cd();

	pad1[ipt][i_vn] = new TPad("pad1","", 0.0, 0.3, 1., 1.);
	pad1[ipt][i_vn]->Draw();
	pad1[ipt][i_vn]->cd();
	pad1[ipt][i_vn]->Range(1.875,0,2.125,307.706);
	pad1[ipt][i_vn]->SetFillColor(0);
	pad1[ipt][i_vn]->SetBorderMode(0);
	pad1[ipt][i_vn]->SetBorderSize(2);
	pad1[ipt][i_vn]->SetBottomMargin(0);
	pad1[ipt][i_vn]->SetFrameBorderMode(0);
	pad1[ipt][i_vn]->SetFrameBorderMode(0);
	pad1[ipt][i_vn]->SetFrameLineWidth(2);
	
	hist_vn[ipt][i_vn]->SetMarkerStyle(20);
	hist_vn[ipt][i_vn]->SetMarkerSize(1.3);
	hist_vn[ipt][i_vn]->SetLineWidth(1);
	hist_vn[ipt][i_vn]->SetLineColor(1);
	hist_vn[ipt][i_vn]->SetMinimum(0);
	hist_vn[ipt][i_vn]->GetXaxis()->SetTitle("m_{kk#pi} [GeV/c^{2}]");
	hist_vn[ipt][i_vn]->GetYaxis()->SetTitle("Events/4 MeV/c^{2}");
	hist_vn[ipt][i_vn]->GetYaxis()->CenterTitle(true);
	hist_vn[ipt][i_vn]->GetYaxis()->SetLabelFont(132);
	hist_vn[ipt][i_vn]->GetYaxis()->SetLabelOffset(0.01);
	hist_vn[ipt][i_vn]->GetYaxis()->SetLabelSize(0.04);
	hist_vn[ipt][i_vn]->GetYaxis()->SetTitleSize(0.05);
	hist_vn[ipt][i_vn]->GetYaxis()->SetTitleOffset(0.97);
	hist_vn[ipt][i_vn]->GetYaxis()->SetTitleFont(132);
	hist_vn[ipt][i_vn]->Draw("E1");
    }

      cheby_gauss[ipt][i_vn] = new TF1(Form("cheby_gauss_%d_%d", ipt, i_vn), chebyshev_doubGauss, 2.13,2.45, 9);
      doubGaus[ipt][i_vn] = new TF1(Form("doubGaus_%d_%d", ipt, i_vn), doubGaus_norm, 2.13,2.45, 6);
      cheby[ipt][i_vn] = new TF1(Form("cheby_%d_%d", ipt, i_vn), chebyshev, 2.13,2.45, 3);      

      cheby_gauss[ipt][i_vn]->SetParameters(1., 1., 1., 1., 1., 1., 1., 1., 1.);
      cheby_gauss[ipt][i_vn]->FixParameter(1, par1[ipt]); //Gauss fraction
      cheby_gauss[ipt][i_vn]->FixParameter(2, par2[ipt]); //Mean
      cheby_gauss[ipt][i_vn]->FixParameter(3, par3[ipt]); //sigma1
      cheby_gauss[ipt][i_vn]->FixParameter(4, par4[ipt]); //sigma2
      cheby_gauss[ipt][i_vn]->SetParLimits(5, 0.0, 5.0); //width factor

      cheby_gauss[ipt][i_vn]->SetParLimits(6, 1, 5000);
      cheby_gauss[ipt][i_vn]->SetParLimits(7, -500, 500);
      cheby_gauss[ipt][i_vn]->SetParLimits(8, -500, 500);


      cheby_gauss[ipt][i_vn]->SetLineWidth(3);
      cheby_gauss[ipt][i_vn]->SetLineColor(kBlue);
      cheby_gauss[ipt][i_vn]->SetNpx(2000);
            
      cheby[ipt][i_vn]->SetNpx(2000);
      cheby[ipt][i_vn]->SetLineColor(kRed);


      //hist_vn[ipt][i_vn]->Fit(cheby_gauss[ipt][i_vn],"Nq", "", 2.13,2.45);
      hist_vn[ipt][i_vn]->Fit(cheby_gauss[ipt][i_vn],"Nq", "", 2.13,2.45);
      //cheby_gauss[ipt][i_vn]->ReleaseParameter(1); 
      //cheby_gauss[ipt][i_vn]->ReleaseParameter(2); 
      cheby_gauss[ipt][i_vn]->ReleaseParameter(3); 
      cheby_gauss[ipt][i_vn]->ReleaseParameter(4); 
      hist_vn[ipt][i_vn]->Fit(cheby_gauss[ipt][i_vn],"SR", "", 2.13,2.45);

      
      doubGaus[ipt][i_vn]->SetParameter(0, cheby_gauss[ipt][i_vn]->GetParameter(0));
      doubGaus[ipt][i_vn]->SetParameter(1, cheby_gauss[ipt][i_vn]->GetParameter(1));
      doubGaus[ipt][i_vn]->SetParameter(2, cheby_gauss[ipt][i_vn]->GetParameter(2));
      doubGaus[ipt][i_vn]->SetParameter(3, cheby_gauss[ipt][i_vn]->GetParameter(3));
      doubGaus[ipt][i_vn]->SetParameter(4, cheby_gauss[ipt][i_vn]->GetParameter(4));
      doubGaus[ipt][i_vn]->SetParameter(5, cheby_gauss[ipt][i_vn]->GetParameter(5));
      doubGaus[ipt][i_vn]->SetNpx(2000);
      doubGaus[ipt][i_vn]->SetLineColor(kGreen);
      
      cheby[ipt][i_vn]->FixParameter(0, cheby_gauss[ipt][i_vn]->GetParameter(6));
      cheby[ipt][i_vn]->FixParameter(1, cheby_gauss[ipt][i_vn]->GetParameter(7));
      cheby[ipt][i_vn]->SetParameter(2, cheby_gauss[ipt][i_vn]->GetParameter(8));
      
      doubGaus[ipt][i_vn]->Draw("SAME");
      cheby[ipt][i_vn]->Draw("SAME");
      
      
      tex1[ipt][i_vn] = new TLatex(0.899713,0.930972,"Pb+Pb,#sqrt{S_{NN}} = 5.02 TeV");
      tex1[ipt][i_vn]->SetNDC();
      tex1[ipt][i_vn]->SetTextAlign(32);
      tex1[ipt][i_vn]->SetTextFont(42);
      tex1[ipt][i_vn]->SetTextSize(0.04);
      tex1[ipt][i_vn]->SetLineWidth(4);
      tex1[ipt][i_vn]->Draw();
      
      tex1[ipt][i_vn] = new TLatex(0.296562,0.928149,"#bf{CMS} #it{Preliminary}");
      tex1[ipt][i_vn]->SetNDC();
      tex1[ipt][i_vn]->SetTextAlign(32);
      tex1[ipt][i_vn]->SetTextFont(42);
      tex1[ipt][i_vn]->SetTextSize(0.04);
      tex1[ipt][i_vn]->SetLineWidth(4);
      tex1[ipt][i_vn]->Draw();
      
      
      tex1[ipt][i_vn]=new TLatex(0.3280802,0.8455026,Form("#bf{%s}", pt[ipt]));
      tex1[ipt][i_vn]->SetNDC();
      tex1[ipt][i_vn]->SetTextAlign(32);
      tex1[ipt][i_vn]->SetTextFont(42);
      tex1[ipt][i_vn]->SetTextSize(0.04);
      tex1[ipt][i_vn]->SetLineWidth(4);
      tex1[ipt][i_vn]->Draw();
      
      BinLowEdge_vn[ipt][i_vn] = hist_vn_[ipt]->GetXaxis()->GetBinLowEdge(i_vn);
      BinUpEdge_vn[ipt][i_vn] = hist_vn_[ipt]->GetXaxis()->GetBinUpEdge(i_vn);
      
      tex1[ipt][i_vn]=new TLatex(0.3266476,0.7904762,Form("#bf{%1.2f < v_{n}^{i} < %1.2f}", BinLowEdge_vn[ipt][i_vn], BinUpEdge_vn[ipt][i_vn]));
      tex1[ipt][i_vn]->SetNDC();
      tex1[ipt][i_vn]->SetTextAlign(32);
      tex1[ipt][i_vn]->SetTextFont(42);
      tex1[ipt][i_vn]->SetTextSize(0.04);
      tex1[ipt][i_vn]->SetLineWidth(4);
      tex1[ipt][i_vn]->Draw();
      
      //********************* Yield calculation *****************************************
      BinWidth[ipt][i_vn] = hist_vn[ipt][i_vn]->GetBinWidth(1);
      yield[ipt][i_vn] = cheby_gauss[ipt][i_vn]->GetParameter(0)/BinWidth[ipt][i_vn];
      yield_error[ipt][i_vn] = cheby_gauss[ipt][i_vn]->GetParError(0)/BinWidth[ipt][i_vn];
      
      //std::cout<<"Yield ["<<ipt<<"]["<<i_vn<<"] = "<<yield[ipt][i_vn]<<"  "<<"Yield error ["<<ipt<<"]["<<i_vn<<"] = "<<yield_error[ipt][i_vn]<<std::endl;
      //*********************************************************************************
      
      
      tex1[ipt][i_vn]=new TLatex(0.3237822,0.7248677,Form("#bf{Yield = %1.0f #pm %1.0f}", yield[ipt][i_vn], yield_error[ipt][i_vn]));
      tex1[ipt][i_vn]->SetNDC();
      tex1[ipt][i_vn]->SetTextAlign(32);
      tex1[ipt][i_vn]->SetTextFont(42);
      tex1[ipt][i_vn]->SetTextSize(0.04);
      tex1[ipt][i_vn]->SetLineWidth(4);
      tex1[ipt][i_vn]->Draw();
      
      leg1[ipt][i_vn]=new TLegend(0.6017192,0.6592593,0.8825215,0.8603175);
      leg1[ipt][i_vn]->SetBorderSize(1);
      leg1[ipt][i_vn]->SetTextFont(10);
      leg1[ipt][i_vn]->SetTextSize(0.03381234);
      leg1[ipt][i_vn]->SetLineColor(1);
      leg1[ipt][i_vn]->SetLineStyle(1);
      leg1[ipt][i_vn]->SetLineWidth(0);
      leg1[ipt][i_vn]->SetFillColor(0);
      leg1[ipt][i_vn]->SetFillStyle(1001);
      leg1[ipt][i_vn]->AddEntry(hist_vn[ipt][i_vn],"Data","lpe");
      leg1[ipt][i_vn]->AddEntry(cheby_gauss[ipt][i_vn],"Fit","l");
      leg1[ipt][i_vn]->AddEntry(doubGaus[ipt][i_vn]," Signal","l");
      leg1[ipt][i_vn]->AddEntry(cheby[ipt][i_vn]," Combinatorial","l");
      leg1[ipt][i_vn]->Draw();
      
      
      //For pull distribution
      Dsmass_pull[ipt][i_vn] = new TH1D(Form("Dsmass_pull_%d_%d",ipt, i_vn),"",50, 2.13,2.45);
      fit_lowbin_ds[ipt][i_vn] = Dsmass_pull[ipt][i_vn]->GetXaxis()->FindBin(fit_range_ds.first);
      fit_highbin_ds[ipt][i_vn] = Dsmass_pull[ipt][i_vn]->GetXaxis()->FindBin(fit_range_ds.second);
      
      
      for(int k =fit_lowbin_ds[ipt][i_vn]; k<=fit_highbin_ds[ipt][i_vn]; k++)
	{
	  bin_upedge_ds[ipt][i_vn] = hist_vn[ipt][i_vn]->GetXaxis()->GetBinUpEdge(k);
	  bin_lowedge_ds[ipt][i_vn] = hist_vn[ipt][i_vn]->GetXaxis()->GetBinLowEdge(k);
	  bin_center_ds[ipt][i_vn] = hist_vn[ipt][i_vn]->GetXaxis()->GetBinCenter(k);
	  fits_bincontent_ds[ipt][i_vn] = cheby_gauss[ipt][i_vn]->Eval(bin_center_ds[ipt][i_vn]);
	  
	  dsmass_bincontent[ipt][i_vn] = hist_vn[ipt][i_vn]->GetBinContent(k);
	  dsmass_binerror[ipt][i_vn] = hist_vn[ipt][i_vn]->GetBinError(k);
	  if(dsmass_binerror[ipt][i_vn] == 0) continue;
	  
	  pull_Ds[ipt][i_vn] = ((dsmass_bincontent[ipt][i_vn] - fits_bincontent_ds[ipt][i_vn])/dsmass_binerror[ipt][i_vn]);
	  Dsmass_pull[ipt][i_vn]->SetBinContent(k, pull_Ds[ipt][i_vn]);  
	}

      if(all_canvas){
	canvas_vn[ipt][i_vn]->cd();
	pad2[ipt][i_vn] = new TPad("pad2","",0.0, 0.0 , 1., 0.3);
	pad2[ipt][i_vn]->Draw();
	pad2[ipt][i_vn]->cd();
	pad2[ipt][i_vn]->Range(1.875313,-8.183824,2.125045,3);
	pad2[ipt][i_vn]->SetFillColor(0);
	pad2[ipt][i_vn]->SetBorderMode(0);
	pad2[ipt][i_vn]->SetBorderSize(2);
	pad2[ipt][i_vn]->SetTickx(1);
	pad2[ipt][i_vn]->SetTicky(1);
	pad2[ipt][i_vn]->SetTopMargin(0);
	pad2[ipt][i_vn]->SetBottomMargin(0.4635108);
	pad2[ipt][i_vn]->SetFrameLineWidth(2);
	pad2[ipt][i_vn]->SetFrameBorderMode(0);
	pad2[ipt][i_vn]->SetFrameLineWidth(2);
	pad2[ipt][i_vn]->SetFrameBorderMode(0);
	
	Dsmass_pull[ipt][i_vn]->Draw("P");
	Dsmass_pull[ipt][i_vn]->SetMarkerStyle(20);
	Dsmass_pull[ipt][i_vn]->SetMarkerSize(1.3);
	Dsmass_pull[ipt][i_vn]->GetXaxis()->SetTitle("m_{kk#pi} [GeV/c^{2}]");
	Dsmass_pull[ipt][i_vn]->GetXaxis()->CenterTitle(true);
	Dsmass_pull[ipt][i_vn]->GetXaxis()->SetLabelFont(132);
	Dsmass_pull[ipt][i_vn]->GetXaxis()->SetLabelOffset(0.01);
	Dsmass_pull[ipt][i_vn]->GetXaxis()->SetLabelSize(0.09);
	Dsmass_pull[ipt][i_vn]->GetXaxis()->SetTitleSize(0.11);
	Dsmass_pull[ipt][i_vn]->GetXaxis()->SetTitleOffset(1.08);
	Dsmass_pull[ipt][i_vn]->GetXaxis()->SetTitleFont(132);
	Dsmass_pull[ipt][i_vn]->GetYaxis()->SetTitle("Pull");
	Dsmass_pull[ipt][i_vn]->GetYaxis()->CenterTitle(true);
	Dsmass_pull[ipt][i_vn]->GetYaxis()->SetLabelFont(132);
	Dsmass_pull[ipt][i_vn]->GetYaxis()->SetLabelOffset(0.01);
	Dsmass_pull[ipt][i_vn]->GetYaxis()->SetLabelSize(0.09);
	Dsmass_pull[ipt][i_vn]->GetYaxis()->SetTitleSize(0.11);
	Dsmass_pull[ipt][i_vn]->GetYaxis()->SetTitleOffset(0.4);
	Dsmass_pull[ipt][i_vn]->GetYaxis()->SetTitleFont(132);
	Dsmass_pull[ipt][i_vn]->SetMaximum(3.);
	Dsmass_pull[ipt][i_vn]->SetMinimum(-3.);
	
	l[ipt][i_vn] = new TLine(1.9, 0.0, 2.1, 0.0);
	l[ipt][i_vn]->SetLineStyle(2);
	l[ipt][i_vn]->SetLineColor(kRed);
	l[ipt][i_vn]->Draw();

	
	//canvas_vn[ipt][i_vn]->Update();
      }//-----all canvas
	//********************** Calculate vn & vn Error *****************************************

      vn_binwise[ipt][i_vn]= hist[ipt]->GetYaxis()->GetBinCenter(i_vn);	

      if(vn_binwise[ipt][i_vn]==0.0){vn_binwise[ipt][i_vn]=0.1;}

      //cent 30-50%
      vn_binwise[0][44]=2.2;
      vn_binwise[2][43]=2.0;
      vn_binwise[3][42]=1.8;
      vn_binwise[3][44]=2.2;
      vn_binwise[3][45]=2.4;


      vn_binwise[5][23]=-2.0; yield[5][23]=14.0;
      vn_binwise[5][24]=-1.8; yield[5][24]=20.0;
      vn_binwise[5][28]=-1.0; yield[5][28]=64.0;
      vn_binwise[5][40]=1.4 ; yield[5][40]=42.0;
      vn_binwise[5][42]=1.8 ; yield[5][42]=12.0;
      vn_binwise[5][43]=2.0 ; yield[5][43]=9.0;
      vn_binwise[5][44]=2.2 ; yield[5][44]=5.0;
      
      if (yield[ipt][i_vn]<0){yield[ipt][i_vn]=yield[ipt][i_vn-1];}
      else yield[ipt][i_vn]=yield[ipt][i_vn];
      
      if(yield[ipt][i_vn]<0.001 || yield[ipt][i_vn]>1000000){
	yield[ipt][i_vn]=0.0;
      }

      //cent 0-10%
      /*yield[0][43]= 30.0;
      yield[1][43]=98.0;
      yield[1][33]=690.0;
      yield[1][31]=560.0;
      yield[1][44]=85.0;
      yield[1][45]=62.0;

      yield[3][20]=6.0;
      yield[3][45]=21.0;
      yield[3][46]=14.0;
      */

      //cent: 10-30%

      
      //cent: 30-50%
      yield[0][44]=25.0;
      yield[0][45]=10.0;
      yield[1][18]=2.0;
      yield[1][46]=3.0;
      yield[2][43]=96.0;
      yield[3][42]=82.0;
      yield[3][44]=30.0;
      yield[3][45]=21.0;

      
      vn_numerator[ipt] += vn_binwise[ipt][i_vn]*yield[ipt][i_vn];
      vn_denominator[ipt] +=  yield[ipt][i_vn];

      //error_var1[ipt] += (((vn_binwise[ipt][i_vn] - vn_ptwise[ipt])*(vn_binwise[ipt][i_vn] - vn_ptwise[ipt]))*(yield_error[ipt][i_vn]*yield_error[ipt][i_vn]));

      error_var1[ipt] += (double)(pow((vn_binwise[ipt][i_vn] - vn_ptwise[ipt]),2.0)*yield_error[ipt][i_vn]);

	error_var3[ipt] +=  yield[ipt][i_vn];


	//Yield vs ith vn 
	//ccc[ipt]= new TCanvas();
	//ccc[ipt]->cd();

	//int max_value = std::max_element(yield[ipt][0], yield[ipt][VN_BIN]);
	//std::cout<<"max value ="<<max_value<<std::endl;
	
	//if (yield[ipt][i_vn] < 0) continue;



	
    }//---end vn loop`---    


    
    
    vn_ptwise[ipt]=vn_numerator[ipt]/vn_denominator[ipt];
    
    if(error_var1[ipt]>0.0 && error_var3[ipt] !=0.0){
      vn_error[ipt]= sqrt(error_var1[ipt])/error_var3[ipt];
    }
    
    hist_vn_ptwise->SetBinContent(ipt+1, vn_ptwise[ipt]);
    hist_vn_ptwise->SetBinError(ipt+1, vn_error[ipt]);
    
  }//--End pT bin loop

  for(int ipt=low_pt_bin; ipt<high_pt_bin; ipt++){

    for(int ivn=low_bin_vn; ivn<=high_bin_vn; ivn++){
      cout<<"vn_binwise["<<ipt<<"]["<<ivn<<"]="<<vn_binwise[ipt][ivn]<<" "<<"yield["<<ipt<<"]["<<ivn<<"]="<<yield[ipt][ivn]<<endl;

      yield_vs_ivn[ipt]->SetBinContent(ivn, yield[ipt][ivn]);    

    
      // cout<<"vn_binwise[3][42]="<<vn_binwise[3][42]<<endl;
    }
    cout<<"{";
    for(int ivn=low_bin_vn; ivn<=high_bin_vn; ivn++){
      cout<<yield[ipt][ivn]<<",";
    }
    cout<<"}"<<endl;
    
    cout<<"vn_numerator["<<ipt<<"]="<<vn_numerator[ipt]<<"  "<<"vn_denominator["<<ipt<<"]="<<vn_denominator[ipt]<<endl;  
    ccc[ipt]= new TCanvas();
    ccc[ipt]->cd();
    yield_vs_ivn[ipt]->Draw();

  }

  
  


  
  TCanvas * c = new TCanvas();
  c->cd();
  c->Range(1.043988,-0.1515815,20.77419,0.1914809);
  c->SetFillColor(0);
  c->SetBorderMode(0);
  c->SetBorderSize(2);
  c->SetGridx();
  c->SetGridy();
  c->SetTickx(1);
  c->SetTicky(1);
  c->SetLeftMargin(0.1498216);
  c->SetRightMargin(0.039239);
  c->SetTopMargin(0.07401033);
  c->SetBottomMargin(0.1910499);
  c->SetFrameBorderMode(0);
  c->SetFrameBorderMode(0);

  hist_vn_ptwise->SetMinimum(-0.1);
  hist_vn_ptwise->SetMaximum(0.2);
  hist_vn_ptwise->SetLineColor(4);
  hist_vn_ptwise->SetMarkerColor(4);
  hist_vn_ptwise->SetMarkerStyle(21);
  hist_vn_ptwise->SetMarkerSize(1.8);
  hist_vn_ptwise->GetXaxis()->SetTitle("p_{T} [GeV/c]");
  hist_vn_ptwise->GetXaxis()->CenterTitle(true);
  hist_vn_ptwise->GetXaxis()->SetLabelFont(132);
  hist_vn_ptwise->GetXaxis()->SetLabelOffset(0.004);
  hist_vn_ptwise->GetXaxis()->SetLabelSize(0.04);
  hist_vn_ptwise->GetXaxis()->SetTitleSize(0.05);
  hist_vn_ptwise->GetXaxis()->SetTitleOffset(1.14);
  hist_vn_ptwise->GetXaxis()->SetTitleFont(132);
  if(isV2){hist_vn_ptwise->GetYaxis()->SetTitle("v_{2} (D_{s}^{#pm})");}
  if(isV3){hist_vn_ptwise->GetYaxis()->SetTitle("v_{3} (D_{s}^{#pm})");}
  
  hist_vn_ptwise->GetYaxis()->CenterTitle(true);
  hist_vn_ptwise->GetYaxis()->SetLabelFont(132);
  hist_vn_ptwise->GetYaxis()->SetLabelOffset(0.015);
  hist_vn_ptwise->GetYaxis()->SetLabelSize(0.04);
  hist_vn_ptwise->GetYaxis()->SetTitleSize(0.06);
  hist_vn_ptwise->GetYaxis()->SetTitleOffset(1.14);
  hist_vn_ptwise->GetYaxis()->SetTitleFont(132);
    
  hist_vn_ptwise->Draw("E1");
  

  TLatex * tex_cms = new TLatex(0.961318,0.955789,"Pb+Pb,#sqrt{S_{NN}} = 5.02 TeV");
  tex_cms->SetNDC();
  tex_cms->SetTextAlign(32);
  tex_cms->SetTextFont(42);
  tex_cms->SetTextSize(0.04);
  tex_cms->SetLineWidth(4);
  tex_cms->Draw();
  
  tex_cms = new TLatex(0.329513,0.951579,"#bf{CMS} #it{Preliminary}");
  tex_cms->SetNDC();
  tex_cms->SetTextAlign(32);
  tex_cms->SetTextFont(42);
  tex_cms->SetTextSize(0.04);
  tex_cms->SetLineWidth(4);
  tex_cms->Draw();
  
  /*if(isV2){TFile * fout = new TFile ("v2_YM.root", "recreate");}
  if(isV3){TFile * fout = new TFile ("v3_YM.root", "recreate");}
  c->cd();
  hist_vn_ptwise->Write();
  if(isV2){c->Print("v2.png");}
  if(isV3){c->Print("v3.png");}
  */
  
  if(isV2){
    for(int ipt_=low_pt_bin; ipt_<high_pt_bin; ipt_++){
      std::cout<<"|-------------------------------------------------------------------|"<<std::endl;
      std::cout<<"|"<<"v2 = "<<vn_ptwise[ipt_]<<"   "<<"v2 Error = " <<vn_error[ipt_]<< "    [ "<<pt[ipt_]<<" ] "<<std::endl;
      std::cout<<"|-------------------------------------------------------------------|"<<std::endl;
    }

    cout<<"v2 ={";
    for(int ipt_=low_pt_bin; ipt_<high_pt_bin; ipt_++){
      cout<<vn_ptwise[ipt_]<<",";
    }
    cout<<"}"<<endl;

    cout<<"v2 Error ={";
    for(int ipt_=low_pt_bin; ipt_<high_pt_bin; ipt_++){
      cout<<vn_error[ipt_]<<",";
    }
    cout<<"}"<<endl;

  }
  
  if(isV3){
    for(int ipt_=low_pt_bin; ipt_<high_pt_bin; ipt_++){
      std::cout<<"|-------------------------------------------------------------------|"<<std::endl;
      std::cout<<"|"<<"v3 = "<<vn_ptwise[ipt_]<<"   "<<"v3 Error = " <<vn_error[ipt_]<< "    [ "<<pt[ipt_]<<" ] "<<std::endl;
      std::cout<<"|-------------------------------------------------------------------|"<<std::endl;
    }
  }

  
}//---- main function ---



