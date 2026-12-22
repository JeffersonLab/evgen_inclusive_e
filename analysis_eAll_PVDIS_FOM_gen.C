// PVDIS figure of merit (relative statistical error of Apv) directly from generator output,
// using a polar angle cut, a momentum cut and one overall event reduction factor.
// No kinematics dependent baffle, detector or trigger efficiency.
//
// root -b -q 'analysis_eAll_PVDIS_FOM_gen.C("gen.root",22,35)'
//
// filename   generator root file, wildcard allowed
// theta_min/max   deg, vertex polar angle cut, any range covered by the generated events
// days, pol  beam time and beam polarization. days=0 means 120 days for 11 GeV and 30 days for 6.6 GeV binning
// nfile      number of generator runs combined in the input. rate is normalized per run.
//            0 means one run per file. set it by hand if the input was merged by hadd
// p_min      GeV, electron momentum cut
// factor     fraction of events kept, multiplied to all rates, to account for acceptance and efficiency loss
//
// output in current dir: PVDIS_FOM_<input name>_theta<min>-<max>deg_p<p_min>_factor<factor>.txt and .png
//
// binning and W>2 GeV cut are the same as solid_gemc/analysis/PVDIS_FOM/analysis_PVDIS_FOM_sim.cxx

#include <iostream>
#include <fstream>
#include <cmath>
#include "TCanvas.h"
#include "TChain.h"
#include "TH2.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TString.h"
#include "TSystem.h"

using namespace std;

void analysis_eAll_PVDIS_FOM_gen(TString filename, double theta_min=22, double theta_max=35,
                            double days=0, double pol=0.85, int nfile=0,
                            double p_min=2, double factor=1./3)
{
   if (theta_min>=theta_max) { cout << "need theta_min < theta_max" << endl; return; }

   // x_min, x_max, Q2_min, Q2_max
   const int Nbin11=15;
   const double bin11[Nbin11][4]={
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
   const int Nbin6=7;
   const double bin6[Nbin6][4]={
      {0.15,0.30, 0.0,14.0}, {0.30,0.35, 0.0,14.0}, {0.35,0.40, 0.0,14.0}, {0.40,0.45, 0.0,14.0},
      {0.45,0.50, 0.0,14.0}, {0.50,0.55, 0.0,14.0}, {0.55,0.80, 0.0,14.0}
   };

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

   // beam energy is not stored, get it from y=1-Ep/E
   T->GetEntry(0);
   const double beam = Ep/(1-y);
   if (beam>12) { cout << "no binning defined for beam energy " << beam << " GeV" << endl; return; }
   const bool Is_11GeV = beam>8;
   if (days==0) days = Is_11GeV ? 120 : 30;
   const int Nbin = Is_11GeV ? Nbin11 : Nbin6;
   const double (*bin)[4] = Is_11GeV ? bin11 : bin6;

   double sum[Nbin11]={0}, sum2[Nbin11]={0}, sum_x[Nbin11]={0}, sum_y[Nbin11]={0}, sum_Q2[Nbin11]={0}, sum_A[Nbin11]={0};
   double theta_lo=180, theta_hi=0, sum_cut=0, sum_bin=0;

   TH2D *hrate = new TH2D("hrate","",100,0,1,140,0,14);

   for (Long64_t i=0; i<T->GetEntries(); i++) {
      T->GetEntry(i);
      theta_lo = min(theta_lo,theta);
      theta_hi = max(theta_hi,theta);
      if (theta<theta_min || theta>theta_max || W<2 || Ep<p_min) continue;

      const double w = rate/nfile*factor;   // Hz
      hrate->Fill(x,Q2,w/1e3);
      sum_cut += w;
      for (int k=0; k<Nbin; k++) {
         if (bin[k][0]<=x && x<bin[k][1] && bin[k][2]<=Q2 && Q2<bin[k][3]) {
            sum_bin   += w;
            sum[k]    += w;
            sum2[k]   += w*w;
            sum_x[k]  += w*x;
            sum_y[k]  += w*y;
            sum_Q2[k] += w*Q2;
            sum_A[k]  += -w*Abeam;   // Abeam is negative
         }
      }
   }

   TString table;
   table += Form("\n%s\nbeam %.2f GeV, theta %g-%g deg, W>2 GeV, p>%g GeV, event reduction factor %.3f, %.0f days, Pb %.2f, %d generator run(s)\n",
          filename.Data(),beam,theta_min,theta_max,p_min,factor,days,pol,nfile);
   if (theta_min<theta_lo-0.1 || theta_max>theta_hi+0.1)
      table += Form("WARNING: events only cover theta %.1f-%.1f deg, rate is missing outside it\n",theta_lo,theta_hi);
   if (sum_cut>0) table += Form("rate passing the cuts %.3f kHz, %.1f%% of it is inside the x,Q2 bins\n",sum_cut/1e3,sum_bin/sum_cut*100);

   // dA/A(Abeam) uses generator Abeam, dA/A(0.84) uses Apv=0.84e-4*Q2, MCerr is the MC statistical error of the rate
   table += Form("\n    x range    Q2 range    <x>   <Q2>    <y>  rate(kHz)  Abeam(ppm)  dA/A(Abeam)%%  dA/A(0.84)%%  MCerr%%\n");

   gStyle->SetOptStat(0);
   TCanvas *c = new TCanvas("c_PVDIS_FOM","c_PVDIS_FOM",1800,700);
   c->Divide(2,1);
   hrate->SetDirectory(0);
   hrate->GetXaxis()->SetRangeUser(0.15,0.85);
   hrate->GetYaxis()->SetRangeUser(0,14);
   if (hrate->GetMinimum(0)>0) hrate->SetMinimum(hrate->GetMinimum(0));   // default log z range hides low rate cells
   // same rate map in both pads, left labels use generator Abeam, right labels use Apv=0.84e-4*Q2
   const char *Aname[2]={"generator Abeam","A=0.84#times10^{-4}Q^{2}"};
   for (int ipad=0; ipad<2; ipad++) {
      c->cd(ipad+1);
      gPad->SetRightMargin(0.15);
      gPad->SetLogz();
      gPad->SetGrid();
      hrate->SetTitle(Form("dA/A (%%) with %s, %.1f GeV, %g<#theta<%g deg, p>%g GeV, factor %.2f, %.0f days;x;Q^{2} (GeV^{2});rate (kHz)",Aname[ipad],beam,theta_min,theta_max,p_min,factor,days));
      hrate->DrawCopy("colz");
   }
   TLatex label;
   label.SetTextSize(0.024);
   label.SetTextAlign(22);

   for (int k=0; k<Nbin; k++) {
      table += Form("  %.2f-%.2f  %4.1f-%4.1f",bin[k][0],bin[k][1],bin[k][2],bin[k][3]);
      if (sum[k]<=0) { table += "   no events\n"; continue; }
      const double x_ave=sum_x[k]/sum[k], y_ave=sum_y[k]/sum[k], Q2_ave=sum_Q2[k]/sum[k], A_ave=sum_A[k]/sum[k];
      const double dA = 1/sqrt(sum[k]*days*86400)/pol;   // absolute error of Apv
      table += Form("  %.3f  %5.2f  %.3f  %9.3f  %10.1f  %12.3f  %11.3f  %6.2f\n",
             x_ave,Q2_ave,y_ave,sum[k]/1e3,A_ave*1e6,dA/A_ave*100,dA/(0.84e-4*Q2_ave)*100,sqrt(sum2[k])/sum[k]*100);
      c->cd(1);
      label.DrawLatex(x_ave,Q2_ave,Form("%.2f",dA/A_ave*100));
      c->cd(2);
      label.DrawLatex(x_ave,Q2_ave,Form("%.2f",dA/(0.84e-4*Q2_ave)*100));
   }

   TString name = gSystem->BaseName(filename);
   name.ReplaceAll(".root","");
   name.ReplaceAll("*","all");
   name = Form("PVDIS_FOM_%s_theta%g-%gdeg_p%g_factor%.2f",name.Data(),theta_min,theta_max,p_min,factor);
   cout << table << endl;
   ofstream(name+".txt") << table;
   c->SaveAs(name+".png");
}
