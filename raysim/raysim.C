////////////////////////////////////////////////////////////////////////////////
///
/// raysim.C
///
/// ROOT macro (interactive) version of the reflective-box photon transport
/// simulation with medium attenuation.
///
/// Usage (from a shell):
///   root raysim.C                  // uses default lambda = 5000 mm
///   root 'raysim.C(2000.0)'        // lambda = 2000 mm
///
/// Usage (from the ROOT prompt):
///   root [0] .x raysim.C(2000.0)
///
/// A photon that has traveled a geometric path length l survives (is not
/// absorbed by the medium) with probability exp(-l/lambda) (Beer-Lambert).
/// Because the exponential distribution is memoryless, this depends only
/// on the total path length l, regardless of how many wall reflections
/// occurred along the way. So attenuation is applied as a POST-HOC weight
/// w = exp(-l/lambda) on top of the purely geometric ray-traced path
/// length, rather than by stochastic photon killing along the path.
///
/// Hoyong Jeong
///
////////////////////////////////////////////////////////////////////////////////



////////////////////////////////////////////////////////////////////////////////
/// Headers
////////////////////////////////////////////////////////////////////////////////
#include <TH1D.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TRandom3.h>
#include <TLegend.h>
#include <TStyle.h>
#include <TROOT.h>

#include <cmath>
#include <cstdio>



////////////////////////////////////////////////////////////////////////////////
/// Scintillator geometry (mm)
////////////////////////////////////////////////////////////////////////////////
static const double Lx =   50.0;
static const double Ly =   50.0;
static const double Lz = 1500.0;



////////////////////////////////////////////////////////////////////////////////
/// Photon
////////////////////////////////////////////////////////////////////////////////
struct Photon
{
	double x , y , z ;
	double dx, dy, dz;
};



////////////////////////////////////////////////////////////////////////////////
/// Full 3D specular reflection ray trace; returns geometric path length
/// to the z=0 sensor (attenuation NOT applied here). nBounceOut receives
/// the TOTAL number of wall reflections encountered before absorption
/// (side walls x/y AND the far z=Lz wall all count).
////////////////////////////////////////////////////////////////////////////////
double propagateGeom(Photon p, int& nBounceOut, int maxBounces = 200000)
{
	double totalLength = 0.;
	nBounceOut = 0;


	for ( int i = 0; i < maxBounces; i++ )
	{
		double tmin = 1.e300;

		//----------------------------------------------------------
		// 0: x = 0
		// 1: x = Lx
		// 2: y = 0
		// 3: y = Ly
		// 4: z = 0 (sensor)
		// 5: z = Lz
		//----------------------------------------------------------
		int hitWall = -1; 

		if      ( p . dx >  1e-15 )
		{
			double t = (Lx  - p . x) / p . dx;
			if ( t < tmin )
			{
				tmin = t;
				hitWall = 1;
			}
		}
		else if ( p . dx < -1e-15 )
		{
			double t = (0.0 - p . x) / p . dx;
			if ( t < tmin )
			{
				tmin = t;
				hitWall = 0;
			}
		}

		if      ( p . dy >  1e-15 )
		{
			double t = (Ly  - p . y) / p . dy;
			if ( t < tmin )
			{
				tmin = t;
				hitWall = 3;
			}
		}
		else if ( p . dy < -1e-15 )
		{
			double t = (0.0 - p . y) / p . dy;
			if ( t < tmin )
			{
				tmin = t;
				hitWall = 2;
			}
		}

		if      ( p . dz >  1e-15 )
		{
			double t = (Lz  - p . z) / p . dz;
			if ( t < tmin )
			{
				tmin = t;
				hitWall = 5;
			}
		}
		else if ( p . dz < -1e-15 )
		{
			double t = (0.0 - p . z) / p . dz;
			if ( t < tmin )
			{
				tmin = t;
				hitWall = 4;
			}
		}
			
		if ( hitWall == -1 ) return -1.0;
		
		// Update photon position
		p . x += p . dx * tmin;
		p . y += p . dy * tmin;
		p . z += p . dz * tmin;
		totalLength += tmin;

		// absorbed at sensor, not counted as a "bounce"
		if ( hitWall == 4 ) return totalLength;
		
		++nBounceOut;

		// Update direction by reflection
		switch ( hitWall )
		{
			case 0:
			case 1:
				p . dx = - p . dx;
				break;
			case 2:
			case 3:
				p . dy = - p . dy;
				break;
			case 5:
				p . dz = - p . dz;
				break;
		}
	}

	return - 1.0;
}



////////////////////////////////////////////////////////////////////////////////
/// Closed-form EXPECTED value of R^n for the number of reflections off a
/// pair of parallel walls separated by width W, given unfolded transverse
/// travel distance D, averaged over a uniform random starting offset in
/// [0,W). This is exact (not an approximation): for a renewal process with
/// spacing W and uniform random phase, the number of points hit in an
/// interval of length D is floor(D/W) with probability (1-frac(D/W)), and
/// floor(D/W)+1 with probability frac(D/W).
////////////////////////////////////////////////////////////////////////////////
double expectedReflectionWeight(double D, double W, double R)
{
	double ratio = D / W;
	double k = std::floor(ratio);
	double frac = ratio - k;

	return std::pow(R, k) * (1.0 - frac * (1.0 - R));
}



////////////////////////////////////////////////////////////////////////////////
/// Main function
////////////////////////////////////////////////////////////////////////////////
void raysim(double lambda = 3800.0, double R = 0.99)
{
	std::printf("Attenuation length lambda = %.3f mm\n", lambda);
	std::printf("Reflection coefficient R  = %.3f\n"   , R     );

	gRandom = new TRandom3(0);
	const Long64_t nPhotons = 100000;

	const double Lmax = 20.0 * Lz;
	const int nbins = 2000;


	//------------------------------------------------------------------------------
	// Unweighted geometric histogram (attenuation NOT applied) -- kept for
	// cross-checking against the no-attenuation result.
	//------------------------------------------------------------------------------
	TH1D* hGeom = new TH1D("hGeom", "Unweighted geometric path length;#ell [mm];pdf [mm^{-1}]", nbins, 0, Lmax);


	//------------------------------------------------------------------------------
	// Attenuation-weighted histogram: each entry filled with weight exp(-l/lambda).
	// After normalization this becomes the conditional distribution g(l|lambda)
	// of DETECTED photons.
	//------------------------------------------------------------------------------
	TH1D* hWeighted = new TH1D("hWeighted", "Attenuation-weighted path length;#ell [mm];pdf [mm^{-1}]", nbins, 0, Lmax);


	//------------------------------------------------------------------------------
	// Third MC: attenuation (lambda) AND reflection loss (R per bounce) combined,
	// using the ACTUAL bounce count from full 3D ray tracing (brute force).
	//------------------------------------------------------------------------------
	TH1D* hWeightedR_MC = new TH1D("hWeightedR_MC", "Attenuation + reflection loss (brute-force bounce count);#ell [mm];pdf [mm^{-1}]", nbins, 0, Lmax);


	//------------------------------------------------------------------------------
	// Cross-check: same quantity, but the R^n factor is replaced by its exact
	// closed-form EXPECTATION over the transverse starting position (x0,y0),
	// using expectedReflectionWeight(). No side-wall simulation needed for
	// this one; it isolates whether the closed-form bounce-count formula
	// matches the brute-force simulation.
	//------------------------------------------------------------------------------
	TH1D* hWeightedR_QA = new TH1D("hWeightedR_QA", "Attenuation + reflection loss (closed-form expectation);#ell [mm];pdf [mm^{-1}]", nbins, 0, Lmax);

	hGeom         -> Sumw2();
	hWeighted     -> Sumw2();
	hWeightedR_MC -> Sumw2();
	hWeightedR_QA -> Sumw2();


	Long64_t nReachedSensor = 0;

	double sumWeight     = 0.0;  // <exp(-l/lambda)>                         -> eta(lambda)
	double sumWeightR_MC = 0.0;  // <exp(-l/lambda) R^n_bounce>, brute force -> eta(lambda,R)
	double sumWeightR_QA = 0.0;  // same, closed-form expectation


	//------------------------------------------------------------------------------
	// Looping over events
	//------------------------------------------------------------------------------
	for ( Long64_t i = 0; i < nPhotons; i++ )
	{
		//----------------------------------------------------------
		// Pick a random position
		//----------------------------------------------------------
		Photon p;
		p . x = gRandom -> Uniform(0, Lx);
		p . y = gRandom -> Uniform(0, Ly);
		p . z = gRandom -> Uniform(0, Lz);

		//----------------------------------------------------------
		// Pick a random direction
		//----------------------------------------------------------
		double mu  = gRandom -> Uniform(-1.0, 1.0   );
		double phi = gRandom -> Uniform( 0.0, 2*M_PI);
		double s   = std::sqrt(1.0 - mu*mu);
		double dx  = s * std::cos(phi);
		double dy  = s * std::sin(phi);
		p . dx = dx;
		p . dy = dy;
		p . dz = mu;

		//----------------------------------------------------------
		// Get propagation length and number of bounces
		//----------------------------------------------------------
		int nBounce = 0;
		double ell = propagateGeom(p, nBounce);
		if ( ell > 0 )
		{
			++nReachedSensor;

			//--------------------------------------
			// Apply attenuation length of the scintillator
			//--------------------------------------
			double wAtten = std::exp(- ell / lambda);
			hGeom     -> Fill(ell);
			hWeighted -> Fill(ell, wAtten);

			sumWeight += wAtten;

			//--------------------------------------
			// Brute-force: actual R^n from the real simulated trajectory.
			//-1------------------------------------
			double wR_MC = wAtten * std::pow(R, nBounce);
			hWeightedR_MC -> Fill(ell, wR_MC);
			sumWeightR_MC += wR_MC;

			//--------------------------------------
			// Closed-form: E[R^n] over uniform (x0,y0), given ell, dx, dy, mu.
			//--------------------------------------
			double Dx = std::fabs(dx) * ell;
			double Dy = std::fabs(dy) * ell;
			double wR_QA = wAtten * (mu > 0 ? R : 1.0) // deterministic z=Lz bounce
			                      * expectedReflectionWeight(Dx, Lx, R)
			                      * expectedReflectionWeight(Dy, Ly, R);
			hWeightedR_QA -> Fill(ell, wR_QA);
			sumWeightR_QA += wR_QA;
		}
	}


	double eta_MC   = sumWeight     / nPhotons;
	double eta_R_MC = sumWeightR_MC / nPhotons;
	double eta_R_QA = sumWeightR_QA / nPhotons;


	std::printf("Reached sensor (geometric, before attenuation): %lld / %lld\n", nReachedSensor, nPhotons);
	std::printf("eta(lambda)        [MC]             = %.6f\n", eta_MC  );
	std::printf("eta(lambda,R)      [brute-force MC] = %.6f\n", eta_R_MC);
	std::printf("eta(lambda,R)      [closed-form QA] = %.6f\n", eta_R_QA);
	std::printf("Relative diff (brute-force vs closed-form) = %.4f %%\n", 100.0 * (eta_R_MC - eta_R_QA) / eta_R_QA);


	hGeom         -> Scale(1.0 / hGeom         -> Integral("width"));
	hWeighted     -> Scale(1.0 / hWeighted     -> Integral("width"));
	hWeightedR_MC -> Scale(1.0 / hWeightedR_MC -> Integral("width"));
	hWeightedR_QA -> Scale(1.0 / hWeightedR_QA -> Integral("width"));


	//------------------------------------------------------------------------------
	// Analytic reference
	//------------------------------------------------------------------------------
	//----------------------------------------------------------
	// Geometric pdf f(l): flat 1/(4L) for l<=2L, then L/l^2 tail.
	//----------------------------------------------------------
	TF1* fGeomAnalytic = new TF1("fGeomAnalytic",
		[](double* x, double* par)
		{
			double l = x[0], L = par[0];
			return (l <= 2.0*L) ? 1.0/(4.0*L) : L/(l*l);
		},
		0, Lmax, 1
	);
	fGeomAnalytic -> SetParameter(0, Lz);

	//----------------------------------------------------------
	// eta(lambda) computed by numerically integrating f(l)*exp(-l/lambda) with ROOT.
	//----------------------------------------------------------
	TF1* fIntegrand = new TF1("fIntegrand",
		[](double* x, double* par)
		{
			double l = x[0], L = par[0], lam = par[1];
			double f = (l <= 2.0*L) ? 1.0/(4.0*L) : L/(l*l);
			return f * std::exp(-l/lam);
		},
		0, Lmax, 2
	);
	fIntegrand -> SetParameter(0, Lz    );
	fIntegrand -> SetParameter(1, lambda);

	//----------------------------------------------------------
	// Integrate out to where exp(-l/lambda) has decayed to negligible level,
	// or Lmax, whichever is larger, to safely capture the tail.
	//----------------------------------------------------------
	double upperLimit = std::max(Lmax, 60.0 * lambda);
	fIntegrand -> SetRange(0, upperLimit);
	double eta_analytic = fIntegrand -> Integral(0, upperLimit, 1e-10);
	std::printf("eta(lambda) analytic (numeric integral) = %.6f\n"   ,                                   eta_analytic);
	std::printf("Relative difference (MC vs analytic)    = %.4f %%\n", 100.0 * (eta_MC - eta_analytic) / eta_analytic);

	//----------------------------------------------------------
	// Conditional detected-path pdf g(l|lambda) = f(l) exp(-l/lambda) / eta(lambda)
	//----------------------------------------------------------
	TF1* fWeightedAnalytic = new TF1("fWeightedAnalytic",
		[](double* x, double* par)
		{
			double l = x[0], L = par[0], lam = par[1], eta = par[2];
			double f = (l <= 2.0*L) ? 1.0/(4.0*L) : L/(l*l);
			return f * std::exp(-l/lam) / eta;
		}, 0, Lmax, 3
	);
	fWeightedAnalytic -> SetParameter(0, Lz          );
	fWeightedAnalytic -> SetParameter(1, lambda      );
	fWeightedAnalytic -> SetParameter(2, eta_analytic);
	fWeightedAnalytic -> SetNpx(4000);
	fWeightedAnalytic -> SetLineColor(kRed);
	fWeightedAnalytic -> SetLineWidth(2);

	fGeomAnalytic -> SetNpx(4000);
	fGeomAnalytic -> SetLineColor(kGreen+2);
	fGeomAnalytic -> SetLineStyle(2);
	fGeomAnalytic -> SetLineWidth(2);


	//------------------------------------------------------------------------------
	// Visualize
	//------------------------------------------------------------------------------
	gStyle -> SetOptStat(0);
	TCanvas* c1 = new TCanvas("c1", "Photon path length: attenuation vs attenuation+reflection", 1000, 750);
	c1 -> SetLogy();

	hWeighted -> SetLineColor(kBlue);
	hWeighted -> SetMarkerColor(kBlue);
	hWeighted -> SetMarkerStyle(20);
	hWeighted -> SetMarkerSize(0.4);
	hWeighted -> GetXaxis()->SetRangeUser(0, Lmax);
	hWeighted -> SetTitle(Form("Detected path length distribution  (#lambda = %.0f mm, R = %.2f);#ell [mm];pdf [mm^{-1}]", lambda, R));

	hWeighted         -> Draw("E");
	fWeightedAnalytic -> Draw("SAME");
	fGeomAnalytic     -> Draw("SAME");

	hWeightedR_MC -> SetLineColor(kMagenta+1);
	hWeightedR_MC -> SetMarkerColor(kMagenta+1);
	hWeightedR_MC -> SetMarkerStyle(21);
	hWeightedR_MC -> SetMarkerSize(0.35);
	hWeightedR_MC -> Draw("E SAME");

	hWeightedR_QA -> SetLineColor(kBlack);
	hWeightedR_QA -> SetLineWidth(2);
	hWeightedR_QA -> SetLineStyle(1);
	hWeightedR_QA -> Draw("HIST SAME");
	
	TLegend* leg = new TLegend(0.40, 0.62, 0.88, 0.88);
	leg -> AddEntry(hWeighted        , "MC: attenuation only, exp(-#ell/#lambda)", "lep");
	leg -> AddEntry(fWeightedAnalytic, "Analytic g(#ell|#lambda) (attenuation only)", "l");
	leg -> AddEntry(fGeomAnalytic    , "f(#ell), no loss (reference)", "l");
	leg -> AddEntry(hWeightedR_MC    , "MC: attenuation + reflection (brute-force n_{bounce})", "lep");
	leg -> AddEntry(hWeightedR_QA    , "Closed-form E[R^{n}] cross-check (attenuation + reflection)", "l");
	leg -> Draw();
	
	c1 -> SaveAs("photon_path_length_attenuated.png" );
	c1 -> SaveAs("photon_path_length_attenuated.root");


	return;
}
