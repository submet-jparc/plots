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
void sourcecalsim(double lambda = 3800.0, double R = 0.99)
{
	std::printf("Attenuation length lambda = %.3f mm\n", lambda);
	std::printf("Reflection coefficient R  = %.3f\n"   , R     );

	gRandom = new TRandom3(0);
	const Long64_t nPhotons = 100000;

	const double Lmax = 20.0 * Lz;
	const unsigned short int nbins = 2000;
	const unsigned short int nscan = 14;
	const double scaninterval = 100.;


	TGraph* gr = new TGraph();
	gr -> SetMarkerStyle(20);


	//------------------------------------------------------------------------------
	// Attenuation (lambda) AND reflection loss (R per bounce) combined,
	// using the ACTUAL bounce count from full 3D ray tracing (brute force).
	//------------------------------------------------------------------------------
	TH1D* h[nscan];
	for ( unsigned short int i = 0; i < nscan; i++ )
	{
		h[i] = new TH1D(Form("h%d", i), Form("h%d", i), nbins, 0, Lmax);
		h[i] -> Sumw2();
	}


	//------------------------------------------------------------------------------
	// Looping over scans
	//------------------------------------------------------------------------------
	Long64_t nReachedSensor = 0;
	double sumWeight = 0.0;
	for (unsigned short int i = 0; i < nscan; i++ )
	{
		nReachedSensor = 0;
		sumWeight = 0.0;

		//------------------------------------------------------------------------------
		// Looping over events
		//------------------------------------------------------------------------------
		for ( Long64_t j = 0; j < nPhotons; j++ )
		{
			//----------------------------------------------------------
			// Pick position
			//----------------------------------------------------------
			Photon p;
			p . x = 10.;
			p . y = 25.;
			p . z = 100. * (i+1);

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

				//--------------------------------------
				// Brute-force: actual R^n from the real simulated trajectory.
				//--------------------------------------
				double wR = wAtten * std::pow(R, nBounce);
				h[i] -> Fill(ell, wR);
				sumWeight += wR;
			}
		}


		double eta = sumWeight / nPhotons;

		std::printf("Reached sensor (geometric, before attenuation): %lld / %lld\n", nReachedSensor, nPhotons);
		std::printf("eta(lambda,R) [brute-force MC] = %.6f\n", eta);

		gr -> SetPoint(i, 100. * (i+1), eta);
//		h[i] -> Scale(1.0 / h[i] -> Integral("width"));
	}


	//------------------------------------------------------------------------------
	// Visualize
	//------------------------------------------------------------------------------
	gStyle -> SetOptStat(0);
	TCanvas* c1 = new TCanvas("c1", "Photon path length", 1400, 400);
	c1 -> Divide(7, 2);
	for ( unsigned short int i = 0; i < 14; i++ )
	{
		c1 -> cd(i+1) -> SetLogy();
		h[i] -> Draw("E");
	}

	TCanvas* c2 = new TCanvas("c2", "Scan", 900, 600);
	gr -> SetTitle(Form("Source Scan Simulation (#lambda = %.0f mm, R = %.3f)", lambda, R));
	gr -> Draw("APL");
//	gr -> GetYaxis() -> SetRangeUser(0., 1.);
	gr -> GetYaxis() -> SetTitle("Photons reached to the PMT; #eta [%]");
	gr -> GetXaxis() -> SetTitle("Source position from the PMT [mm]");


	//------------------------------------------------------------------------------
	// Compare
	// Values were read from images at group meeting.
	// May be less accurate. Sejun knows the exact numbers?
	//------------------------------------------------------------------------------
	double x[14]     = {100., 200., 300., 400., 500., 600., 700., 800., 900., 1000., 1100., 1200., 1300., 1400.};
	double yg4[14]   = {7.8 , 7.3 , 6.8 , 6.45, 6.1 , 5.75, 5.4 , 5.2 , 4.95,  4.8 ,  4.55,  4.35,  4.25,  4.15};
	double y1300[14] = {7.26, 5.88, 5.27, 4.82, 4.69, 4.43, 4.16, 4.06, 4.16,  3.87,  4.00,  3.05,  3.67,  3.80};

	double yg4_norm[14]   = {0.};
	double y1300_norm[14] = {0.};

	// Normalize to the fastsim result; from NPE to percent.
	for ( unsigned short int i = 0; i < 14; i++ )
	{
		yg4_norm[i]   = yg4[i]   / yg4[13]   * (gr -> GetY())[13];
		y1300_norm[i] = y1300[i] / y1300[13] * (gr -> GetY())[13];
	}


	TGraph* gr_g4 = new TGraph(14, x, yg4_norm);
	gr_g4 -> SetMarkerStyle(21);
	gr_g4 -> SetMarkerColor(kBlue);
	gr_g4 -> SetLineColor(kBlue);

	TGraph* gr_1300 = new TGraph(14, x, y1300_norm);
	gr_1300 -> SetMarkerStyle(22);
	gr_1300 -> SetMarkerColor(kRed);
	gr_1300 -> SetLineColor(kRed);

	gr_g4   -> Draw("samePL");
	gr_1300 -> Draw("samePL");
	

	TLegend* leg = new TLegend(0.40, 0.62, 0.88, 0.88);
	leg -> AddEntry(gr     , "FastMC: attenuation + reflection (brute-force n_{bounce})", "p");
	leg -> AddEntry(gr_g4  , "Geant4 MC"                                                , "p");
	leg -> AddEntry(gr_1300, "Measurement at 1300 V"                                    , "p");
	leg -> Draw();

	c2 -> SaveAs("sourcecalsim.png" );
	c2 -> SaveAs("sourcecalsim.root");

	return;
}
