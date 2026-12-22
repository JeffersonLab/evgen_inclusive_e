// PVDIS physics projection for 11 GeV LD2 directly from generator output. statistical error only.
// 1. A/Q2 vs x   2. error of sin2thetaW per bin   3,4. dA/A when changing theta_max or theta_min
//
// root -b -q 'analysis_eAll_PVDIS_physics_gen.C("gen.root",22,35)'
//
// arguments, binning and W>2 GeV cut are the same as analysis_eAll_PVDIS_FOM_gen.C
//
// Apv is generator Abeam. it needs file made after the Abeam fix, a warning is printed for older file
//
// dA/ds for sin2thetaW error is from isoscalar parton model without strange quark and with valence quark only in a3 term
//   |A| = GF*Q2/(4*sqrt(2)*pi*alpha)*6/5*[(3/2-10/3*s) + Y*(3/2-6*s)], s=sin2thetaW, Y=(1-(1-y)^2)/(1+(1-y)^2)
// compared to CT14nlo at 22-35 deg, |A| agrees within 0.4%, dA/ds is larger by 8% at x=0.25, 3% at x=0.42, <1% at x>0.55

#include <iostream>
#include <fstream>
#include <cmath>
#include "TCanvas.h"
#include "TChain.h"
#include "TGraphErrors.h"
#include "TH1.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"
#include "TString.h"
#include "TSystem.h"

using namespace std;

void analysis_eAll_PVDIS_physics_gen(TString filename, double theta_min=22, double theta_max=35,
                            double days=120, double pol=0.85, int nfile=0,
                            double p_min=2, double factor=1./3)
{
   if (theta_min>=theta_max) { cout << "need theta_min < theta_max" << endl; return; }

   const double s2w=0.232;   // same as include/constants.h
   const double A0=1.166389e-5/(4*sqrt(2)*M_PI/137.0359895)*6/5;

   // x_min, x_max, Q2_min, Q2_max
   const int Nbin=15;
   const double bin[Nbin][4]={
      {0.20,0.30, 0.0,14.0},
      {0.30,0.35, 0.0,14.0},
      {0.35,0.40, 0.0, 5.8}, {0.35,0.40, 5.8,14.0},
      {0.40,0.45, 0.0, 6.4}, {0.40,0.45, 6.4,14.0},
      {0.45,0.50, 0.0, 7.0}, {0.45,0.50, 7.0,14.0},
      {0.50,0.55, 0.0, 7.6}, {0.50,0.55, 7.6,14.0},
      {0.55,0.60, 0.0, 8.2}, {0.55,0.60, 8.2,14.0},
      {0.60,0.67, 0.0, 8.8}, {0.60,0.67, 8.8,14.0},
      {0.67,0.80, 0.0,14.0}
   };
   // x bins for theta scan, all Q2
   const int Nscan=5;
   const double scan[Nscan][2]={{0.20,0.30},{0.35,0.40},{0.45,0.50},{0.55,0.60},{0.67,0.80}};
   const int color[Nscan]={kBlue+1,kAzure+7,kGreen+2,kOrange+7,kRed+1};

   TChain *T = new TChain("T");
   int nadded = T->Add(filename);
   if (nfile==0) nfile = nadded;
   if (T->GetEntries()==0) { cout << "no events in " << filename << endl; return; }

   double x,y,W,Q2,Ep,theta,rate,Abeam;
   T->SetBranchStatus("*",0);
   for (const char *name : {"x","y","W","Q2","Ep","theta","rate","Abeam"}) T->SetBranchStatus(name,1);
   T->SetBranchAddress("x",&x);
   T->SetBranchAddress("y",&y);
   T->SetBranchAddress("W",&W);
   T->SetBranchAddress("Q2",&Q2);
   T->SetBranchAddress("Ep",&Ep);
   T->SetBranchAddress("theta",&theta);
   T->SetBranchAddress("rate",&rate);
   T->SetBranchAddress("Abeam",&Abeam);

   T->GetEntry(0);
   const double beam = Ep/(1-y);
   if (fabs(beam-11)>0.1) { cout << "only for 11 GeV, beam energy is " << beam << " GeV" << endl; return; }

   double sum[Nbin]={0}, sum_x[Nbin]={0}, sum_Q2[Nbin]={0}, sum_A[Nbin]={0}, sum_dAds[Nbin]={0}, sum_Amodel[Nbin]={0};
   double theta_lo=180, theta_hi=0;
   TH1D *hN[Nscan], *hA[Nscan];   // rate and rate*A vs theta, 0.5 deg bin
   for (int k=0; k<Nscan; k++) {
      hN[k] = new TH1D(Form("hN%d",k),"",360,0,180);
      hA[k] = new TH1D(Form("hA%d",k),"",360,0,180);
      hN[k]->SetDirectory(0);
      hA[k]->SetDirectory(0);
   }

   for (Long64_t i=0; i<T->GetEntries(); i++) {
      T->GetEntry(i);
      theta_lo = min(theta_lo,theta);
      theta_hi = max(theta_hi,theta);
      if (W<2 || Ep<p_min) continue;

      const double w = rate/nfile*factor;   // Hz
      const double Y = (1-(1-y)*(1-y))/(1+(1-y)*(1-y));
      const double A = -Abeam;   // Abeam is negative
      const double Amodel = A0*Q2*((1.5-10./3*s2w)+Y*(1.5-6*s2w));
      const double dAds = A0*Q2*(10./3+6*Y);
      for (int k=0; k<Nscan; k++) {
         if (scan[k][0]<=x && x<scan[k][1]) { hN[k]->Fill(theta,w); hA[k]->Fill(theta,w*A); }
      }
      if (theta<theta_min || theta>theta_max) continue;
      for (int k=0; k<Nbin; k++) {
         if (bin[k][0]<=x && x<bin[k][1] && bin[k][2]<=Q2 && Q2<bin[k][3]) {
            sum[k]      += w;
            sum_x[k]    += w*x;
            sum_Q2[k]   += w*Q2;
            sum_A[k]    += w*A;
            sum_dAds[k] += w*dAds;
            sum_Amodel[k] += w*Amodel;
         }
      }
   }

   const TString cut = Form("%g<#theta<%g deg, p>%g GeV, factor %.2f, %.0f days",theta_min,theta_max,p_min,factor,days);
   TString table;
   table += Form("\n%s\nbeam %.2f GeV, theta %g-%g deg, W>2 GeV, p>%g GeV, event reduction factor %.3f, %.0f days, Pb %.2f, %d generator run(s)\n",
          filename.Data(),beam,theta_min,theta_max,p_min,factor,days,pol,nfile);
   if (theta_min<theta_lo-0.1 || theta_max>theta_hi+0.1)
      table += Form("WARNING: events only cover theta %.1f-%.1f deg, rate is missing outside it\n",theta_lo,theta_hi);
   table += "LD2 only, Apv is generator Abeam, statistical error only\n";
   table += "\n    x range    Q2 range    <x>   <Q2>  rate(kHz)  A/Q2(ppm/GeV2)  error  dA/A%  d(sin2thetaW)  relative%\n";

   TGraphErrors *gA = new TGraphErrors(), *gs = new TGraphErrors();
   double weight=0, diff_max=0;
   for (int k=0; k<Nbin; k++) {
      table += Form("  %.2f-%.2f  %4.1f-%4.1f",bin[k][0],bin[k][1],bin[k][2],bin[k][3]);
      if (sum[k]<=0) { table += "   no events\n"; continue; }
      const double x_ave=sum_x[k]/sum[k], Q2_ave=sum_Q2[k]/sum[k], A_ave=sum_A[k]/sum[k];
      const double dA = 1/sqrt(sum[k]*days*86400)/pol;   // absolute error of Apv
      const double ds = dA/(sum_dAds[k]/sum[k]);
      weight += 1/ds/ds;
      diff_max = max(diff_max,fabs(sum_A[k]/sum_Amodel[k]-1));
      const int n = gA->GetN();
      gA->SetPoint(n,x_ave,A_ave/Q2_ave*1e6);
      gA->SetPointError(n,0,dA/Q2_ave*1e6);
      gs->SetPoint(n,x_ave,s2w);
      gs->SetPointError(n,0,ds);
      table += Form("  %.3f  %5.2f  %9.3f  %14.2f  %5.2f  %.3f  %13.5f  %9.3f\n",
             x_ave,Q2_ave,sum[k]/1e3,A_ave/Q2_ave*1e6,dA/Q2_ave*1e6,dA/A_ave*100,ds,ds/s2w*100);
   }
   if (weight<=0) { cout << table << "no events in any bin" << endl; return; }
   const double ds_all = 1/sqrt(weight);
   table += Form("\nall bins combined, d(sin2thetaW) = %.5f (%.3f%%)\n",ds_all,ds_all/s2w*100);

   if (diff_max>0.03)
      table += Form("WARNING: Abeam is up to %.0f%% different from LD2 parton model. file is not LD2 or made before the Abeam fix\n",diff_max*100);

   gStyle->SetOptStat(0);
   TCanvas *c = new TCanvas("c_PVDIS_physics","c_PVDIS_physics",1600,1200);
   c->Divide(2,2);
   for (int i=1; i<=4; i++) { c->cd(i); gPad->SetGrid(); gPad->SetLeftMargin(0.13); }

   c->cd(1);
   TH1 *f1 = gPad->DrawFrame(0.15,80,0.85,104,"projected LD2 A/Q^{2}, "+cut+";x;|A_{PV}|/Q^{2} (ppm/GeV^{2})");
   f1->GetYaxis()->SetTitleOffset(1.4);
   TLine *l1 = new TLine(0.15,84,0.85,84);
   l1->SetLineStyle(2);
   l1->Draw();
   gA->SetMarkerStyle(20);
   gA->SetMarkerColor(kBlue+1);
   gA->SetLineColor(kBlue+1);
   gA->Draw("P");
   TLegend *leg1 = new TLegend(0.45,0.76,0.88,0.88);
   leg1->AddEntry(gA,"generator Abeam, stat. error","pe");
   leg1->AddEntry(l1,"0.84#times10^{-4}Q^{2}","l");
   leg1->Draw();

   c->cd(2);
   TH1 *f2 = gPad->DrawFrame(0.15,s2w-0.0025,0.85,s2w+0.0025,Form("projected sin^{2}#theta_{W}, all bins #pm%.5f (stat.);x;sin^{2}#theta_{W}",ds_all));
   f2->GetYaxis()->SetTitleOffset(1.9);
   gs->SetMarkerStyle(20);
   gs->SetMarkerColor(kRed+1);
   gs->SetLineColor(kRed+1);
   gs->Draw("P");

   // theta scan
   for (int side=0; side<2; side++) {
      c->cd(3+side);
      const double lo = side==0 ? theta_min+1 : theta_lo;
      const double hi = side==0 ? theta_hi    : theta_max-1;
      TString title = side==0 ? Form("change #theta_{max}, #theta_{min}=%g deg;#theta_{max} (deg);dA/A (%%)",theta_min)
                              : Form("change #theta_{min}, #theta_{max}=%g deg;#theta_{min} (deg);dA/A (%%)",theta_max);
      gPad->DrawFrame(lo-1,0,hi+1,1.5,title);
      TLegend *leg = side==0 ? new TLegend(0.65,0.62,0.88,0.88) : new TLegend(0.16,0.62,0.39,0.88);
      for (int k=0; k<Nscan; k++) {
         TGraph *g = new TGraph();
         for (double t=ceil(lo); t<=hi+0.01; t+=1) {
            const int b1 = hN[k]->FindBin((side==0 ? theta_min : t)+1e-6);
            const int b2 = hN[k]->FindBin((side==0 ? t : theta_max)-1e-6);
            const double N = hN[k]->Integral(b1,b2), NA = hA[k]->Integral(b1,b2);
            if (N>0) g->SetPoint(g->GetN(),t,100/sqrt(N*days*86400)/pol/(NA/N));
         }
         g->SetLineColor(color[k]);
         g->SetLineWidth(2);
         if (g->GetN()>0) g->Draw("L");
         leg->AddEntry(g,Form("%.2f<x<%.2f",scan[k][0],scan[k][1]),"l");
      }
      TLine *now = new TLine(side==0 ? theta_max : theta_min,0,side==0 ? theta_max : theta_min,1.5);
      now->SetLineStyle(2);
      now->Draw();
      leg->Draw();
   }

   TString name = gSystem->BaseName(filename);
   name.ReplaceAll(".root","");
   name.ReplaceAll("*","all");
   name = Form("PVDIS_physics_%s_theta%g-%gdeg_p%g_factor%.2f",name.Data(),theta_min,theta_max,p_min,factor);
   cout << table << endl;
   ofstream(name+".txt") << table;
   c->SaveAs(name+".png");
}
