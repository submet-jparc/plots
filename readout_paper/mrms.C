////////////////////////////////////////////////////////////////////////////////
///
///   mrms.C
///
/// - Description
///   Mean pedestal RMS distribution. You need the tree file to run this.
///
/// - Good sample
///   kuhepex-master:/data3/submet_exp/e00006/tree/2.1.0_speinfo/r00020_spill.root
///
/// - How to use
///   Running `root -q -b 'mrms.C("tree_file.root")'` generates a plot in PDF/PNG format.
///
/// - Author
///   Hoyong Jeong (hoyong5419@korea.ac.kr)
///
////////////////////////////////////////////////////////////////////////////////



///-----------------------------------------------------------------------------
/// Style
///-----------------------------------------------------------------------------
#include "../SUBMETStyle.h"



void mrms(const char* treeFile = "r00020_spill.root")
{
	///-----------------------------------------------------------------------------
	/// Config
	///-----------------------------------------------------------------------------
	const double ADCToV = .28;



	///-----------------------------------------------------------------------------
	/// Apply style
	///-----------------------------------------------------------------------------
	SUBMETStyle::SetSUBMETStyle();



	///-----------------------------------------------------------------------------
	/// Get tree
	///-----------------------------------------------------------------------------
	TFile* file = new TFile(treeFile);
	TTree* tree = (TTree*) file -> Get("tree");
	unsigned long int N = tree -> GetEntries();
	N = N > 10000 ? 10000 : N;
	cout << N << " entries" << endl;



	///-----------------------------------------------------------------------------
	/// Calculate mean of pedestal RMS for each channel
	///-----------------------------------------------------------------------------
	std::vector<double>* event_volt_rms_abe = 0;
	tree -> SetBranchAddress("event_volt_rms_abe", &event_volt_rms_abe);

	double mrms[160] = {0.};
	for ( unsigned long int i = 0; i < N; ++i )
	{
		tree -> GetEntry(i);
		for ( unsigned short int ch = 0; ch < 160; ++ch )
		{
			mrms[ch] += ADCToV * event_volt_rms_abe -> at(ch) / N;
		}
	}



	///-----------------------------------------------------------------------------
	/// Fill hist
	///-----------------------------------------------------------------------------
	TH1D* hmrms = new TH1D("hmrms", "", 20, .3, .4);
	hmrms -> SetTitle(";Mean of pedestal RMS (mV);Number of Channels");
	for ( unsigned short int ch = 0; ch < 160; ++ch )
	{
		hmrms -> Fill(mrms[ch]);
	}



	///-----------------------------------------------------------------------------
	/// Canvas
	///-----------------------------------------------------------------------------
	TCanvas* cmrms = SUBMETStyle::MakeCanvas("cmrms", false);



	///-----------------------------------------------------------------------------
	/// Draw and save
	///-----------------------------------------------------------------------------
	hmrms -> Draw();
	hmrms -> SetFillColor(SUBMETStyle::Brick());
	SUBMETStyle::DrawLabels(-1, "");
	cmrms -> SaveAs("mrms.pdf");
	cmrms -> SaveAs("mrms.png");



	///-----------------------------------------------------------------------------
	/// Finalize
	///-----------------------------------------------------------------------------
//	delete cmrms;
//	file -> Close();


	return;
}
