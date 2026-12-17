////////////////////////////////////////////////////////////////////////////////
///
///   PlotPedestalEMS.C
///
///   This script was written to plot pedestal RMS plots
/// for insertion into a SUBMET readout paper.
///
///   Usage: root PlotPedestalRMS.C
///
///   2026. 7. 19. Hoyong Jeong (hoyong5419@korea.ac.kr)
///
///////////////////////////////////////////////////////////////////////////////



///////////////////////////////////////////////////////////////////////////////
/// Main macro function
///////////////////////////////////////////////////////////////////////////////
void PlotPedestalRMS()
{
	//------------------------------------------------------------------------------
	// Open data
	//------------------------------------------------------------------------------
	// Target file name
//	const TString fileName = Form("/data3/submet_exp/e00000/tree/2.1.0_bsdspe_info/r00017_spill.root");
	const TString fileName = Form("r00017_spill.root");

	// Open file
	TFile* file = new TFile(fileName . Data());
	if ( ! file -> IsOpen() )
	{
		cout << "Could not open file " << fileName . Data() << endl;
		return;
	}

	// Get tree
	TTree* tree = (TTree*) file -> Get("tree");
	if ( ! tree )
	{
		cout << "Could not get tree" << endl;
		return;
	}

	const unsigned long int entries = tree -> GetEntries();



	//------------------------------------------------------------------------------
	// Tree setup
	//------------------------------------------------------------------------------
	std::vector<double>* event_volt_rms_abe = 0;
	tree -> SetBranchAddress("event_volt_rms_abe", &event_volt_rms_abe);



	//------------------------------------------------------------------------------
	// Config
	//------------------------------------------------------------------------------
	// Representative channel
	const unsigned short int chRep = 0;

	unsigned short int ch = 0;

	// Declare pedestal RMS spectra
	TH1D* hRMS[160];
	for ( ch = 0; ch < 160; ch++ ) hRMS[ch] = new TH1D(Form("hRMS_%d", ch), Form("RMS_%d", ch), 700, 0., .7);

	// Mean of pedestal RMS spectrum
	TH1D* hRMSMean = new TH1D("hRMSMean", "", 70, 0., .7);



	//------------------------------------------------------------------------------
	// Looping over entries
	//------------------------------------------------------------------------------
//	for ( unsigned long int i = 0; i < entries; i++ )
	for ( unsigned long int i = 0; i < 10000; i++ )
	{
		tree -> GetEntry(i);
		for ( ch = 0; ch < 160; ch++ )
		{
			hRMS[ch] -> Fill(event_volt_rms_abe -> at(ch) * ADCToV);
		}
	}



	//------------------------------------------------------------------------------
	// Looping over channels
	//------------------------------------------------------------------------------
	for ( ch = 0; ch < 160; ch++ ) hRMSMean -> Fill(hRMS[ch] -> GetMean());



	//------------------------------------------------------------------------------
	// Vis
	//------------------------------------------------------------------------------
	// RMS spectrum for each channel
	TCanvas* cRMS = new TCanvas("cRMS", "RMS Spectra", 1600, 1000);
	cRMS -> Divide(16, 10);
	for ( ch = 0; ch < 160; ch++ )
	{
		cRMS -> cd(ch + 1);
		hRMS[ch] -> Draw();
	}

	// Representative channel
	TCanvas* cRep = new TCanvas("cRep", "RMS Spectrum of the Representative Channel", 900, 600);
	hRMS[chRep] -> Draw();

	// Mean of RMS
	TCanvas* cRMSMean = new TCanvas("cRMSMean", "Mean of RMS Spectra", 900, 600);
	hRMSMean -> Draw("HIST");

	// Style
	gStyle -> SetOptStat(0);

	hRMSMean -> GetXaxis() -> SetTitle("Mean of Pedestal RMS (mV)");
	hRMSMean -> GetYaxis() -> SetTitle("Number of Channels");
	hRMSMean -> SetFillColor(TColor::GetColor("#9c9ca1"));

	Double_t t = gPad -> GetTopMargin();
	Double_t l = gPad -> GetLeftMargin();
	Double_t y = 1 - t + 0.2 * t;   // just above the frame, as in cmsstyle

	TLatex latex;
	latex . SetNDC();
	latex . SetTextAngle(0);
	latex . SetTextColor(kBlack);

	// Experiment name: bold, precision 2
	latex . SetTextFont(62);
	latex . SetTextAlign(11);
	latex . SetTextSize(.5 * t);
	latex . DrawLatex(l, y, "SUBMET");

	cRMSMean -> SaveAs("hRMSMean.pdf");



	//------------------------------------------------------------------------------
	// Finalize
	//------------------------------------------------------------------------------
	return;
}
