////////////////////////////////////////////////////////////////////////////////
///
///   dt.C
///
/// - Description
///   This script draws the timing resolution plot for the SUBMET readout paper.
/// The in-chip dt distributions for 80 pairs were measured, and one of them is
/// presented as a demonstration.
///
/// - How to use
///   Running `root -q -b dt.C` generates a plot in PDF format.
///
///
/// - Author
///   Hoyong Jeong (hoyong5419@korea.ac.kr)
///
////////////////////////////////////////////////////////////////////////////////



///-----------------------------------------------------------------------------
/// Style
///-----------------------------------------------------------------------------
#include "../SUBMETStyle.h"



void dt()
{
	///-----------------------------------------------------------------------------
	/// Get measurement result from e00011
	///-----------------------------------------------------------------------------
	TFile* file = new TFile("dt.root");


	//----------------------------------------------------------
	// Histogram naming convention is hdt_XXX_YYY.
	// (XXX, YYY) runs like (000, 001), (002, 003), ..., (158, 159).
	//----------------------------------------------------------
	TH1D* hdt = (TH1D*) file -> Get("hdt_022_023");



	///-----------------------------------------------------------------------------
	/// Canvas
	///-----------------------------------------------------------------------------
	SUBMETStyle::SetSUBMETStyle();
	TCanvas* cdt = SUBMETStyle::MakeCanvas("cdt", false);



	///-----------------------------------------------------------------------------
	/// Draw and save
	///-----------------------------------------------------------------------------
	hdt -> Draw();
	hdt -> SetFillColor(SUBMETStyle::Brick());
	hdt -> GetXaxis() -> SetTitle("#Delta#it{t} (ns)");
	SUBMETStyle::DrawLabels(-1, "");
	cdt -> SaveAs("dt.pdf");
	cdt -> SaveAs("dt.png");



	///-----------------------------------------------------------------------------
	/// Finalize
	///-----------------------------------------------------------------------------
//	delete cdt;
//	file -> Close();


	return;
}
