////////////////////////////////////////////////////////////////////////////////
///
///   SUBMETStyle.h
///
///   ROOT-based SUBMET plotting style guide.
///   Simplified from the CMS style (https://github.com/cms-cat/cmsstyle).
///
///   How to use:
/// 1. `#include "SUBMETStyle.h"`
/// 2. Call `SUBMETStyle::SetSUBMETStyle();` BEFORE creating histograms.
/// 3. `TCanvas *c = SUBMETStyle::MakeCanvas("c");`
/// 4. Draw your objects.
/// 5. `SUBMETStyle::DrawLabels(1.2e21, "Preliminary");`
///
////////////////////////////////////////////////////////////////////////////////



#ifndef SUBMETSTYLE_H
#define SUBMETSTYLE_H



///-----------------------------------------------------------------------------
/// Headers
///-----------------------------------------------------------------------------
#include "TCanvas.h"
#include "TLatex.h"
#include "TROOT.h"
#include "TString.h"
#include "TStyle.h"
#include "TVirtualPad.h"



namespace SUBMETStyle
{
	///-----------------------------------------------------------------------------
	/// Warm, muted color set. Usage: h -> SetLineColor(SUBMETStyle::Brick());
	/// Use them in this order.
	///-----------------------------------------------------------------------------
	inline Int_t Brick()   { static const Int_t c = TColor::GetColor("#9E3D32"); return c; }
	inline Int_t Amber()   { static const Int_t c = TColor::GetColor("#E08A2E"); return c; }
	inline Int_t Teal()    { static const Int_t c = TColor::GetColor("#35737A"); return c; }
	inline Int_t Mustard() { static const Int_t c = TColor::GetColor("#E5C75F"); return c; }
	inline Int_t Plum()    { static const Int_t c = TColor::GetColor("#6F3F6B"); return c; }
	inline Int_t Olive()   { static const Int_t c = TColor::GetColor("#7F9146"); return c; }
	inline Int_t Rose()    { static const Int_t c = TColor::GetColor("#D9867C"); return c; }
	inline Int_t Cocoa()   { static const Int_t c = TColor::GetColor("#4E382F"); return c; }


	///-----------------------------------------------------------------------------
	/// Method to setup the style for the ROOT session
	///   force: also apply this style to objects read from files
	///-----------------------------------------------------------------------------
	inline void SetSUBMETStyle(bool force = true)
	{
		static TStyle* style = nullptr;
		if ( ! style ) style = new TStyle("SUBMETStyle", "SUBMET style");


		//----------------------------------------------------------
		// Canvas, pad, frame
		//----------------------------------------------------------
		style -> SetCanvasColor(kWhite);
		style -> SetCanvasBorderMode(0);
		style -> SetCanvasDefW(600);
		style -> SetCanvasDefH(600);
		style -> SetPadColor(kWhite);
		style -> SetPadBorderMode(0);
		style -> SetFrameBorderMode(0);
		style -> SetFrameFillColor(kWhite);
		style -> SetFrameLineWidth(1);


		//----------------------------------------------------------
		// Margins
		//----------------------------------------------------------
		style -> SetPadTopMargin(.07);
		style -> SetPadBottomMargin(.13);
		style -> SetPadLeftMargin(.16);
		style -> SetPadRightMargin(.05);


		//----------------------------------------------------------
		// Histograms and graphs
		//----------------------------------------------------------
		style -> SetHistLineColor(kBlack);
		style -> SetHistLineWidth(2);
		style -> SetMarkerStyle(kFullCircle);
		style -> SetMarkerSize(1.);
		style -> SetEndErrorSize(2);


		//----------------------------------------------------------
		// No title, stat box, or fit box
		//----------------------------------------------------------
		style -> SetOptTitle(0);
		style -> SetOptStat(0);
		style -> SetOptFit(0);


		//----------------------------------------------------------
		// Axes
		//----------------------------------------------------------
		style -> SetTitleFont(42, "XYZ");
		style -> SetTitleSize(.05, "XYZ");
		style -> SetTitleOffset(1.15, "X");
		style -> SetTitleOffset(1.45, "Y");
		style -> SetLabelFont(42, "XYZ");
		style -> SetLabelSize(.042, "XYZ");
		style -> SetLabelOffset(.01, "XYZ");
		style -> SetTickLength(.03, "XYZ");
		style -> SetNdivisions(510, "XYZ");
		style -> SetPadTickX(1);
		style -> SetPadTickY(1);


		//----------------------------------------------------------
		// Legend
		//----------------------------------------------------------
		style -> SetLegendBorderSize(0);
		style -> SetLegendFillColor(0);
		style -> SetLegendFont(42);
		style -> SetLegendTextSize(.04);


		style -> cd();
		gROOT -> ForceStyle(force);
	}



	///-----------------------------------------------------------------------------
	/// Square (600x600) or wide (800x600) canvas
	///-----------------------------------------------------------------------------
	inline TCanvas* MakeCanvas(const char* name, bool square = true)
	{
		//----------------------------------------------------------
		// ROOT scales these with the pad width, so wide canvases need smaller values
		//----------------------------------------------------------
		gStyle -> SetTitleOffset(square ? 1.45 : 1.1, "Y");


		TCanvas* c = new TCanvas(name, name, square ? 600 : 800, 600);
		c -> SetLeftMargin(square ? .16 : .12);


		return c;
	}



	///-----------------------------------------------------------------------------
	/// "N_{POT} = a.bc x 10^{n}"
	///-----------------------------------------------------------------------------
	inline TString FormatNPOT(double npot, int decimals = 2)
	{
		const TString sci = TString::Format("%.*e", decimals, npot); // e.g. 1.20e+21
		const Ssiz_t e = sci . Index("e");
		const TString mantissa = sci(0, e);
		const int exponent = TString(sci(e + 1, sci.Length())).Atoi();


		return TString::Format("N_{POT} = %s #times 10^{%d}", mantissa.Data(), exponent);
	}



	///-----------------------------------------------------------------------------
	/// "SUBMET <extra>" at the top left (above the frame), N_POT at the top right.
	/// Call after drawing. npot <= 0 hides the N_POT text (e.g. cosmic data).
	///-----------------------------------------------------------------------------
	inline void DrawLabels(double npot = -1., const char *extra = "Preliminary")
	{
		if ( ! gPad ) return;
		gPad -> Update();


		const double left  = gPad -> GetLeftMargin();
		const double right = gPad -> GetRightMargin();
		const double top   = gPad -> GetTopMargin();
		const double y     = 1. - top + .2 * top; // slightly above the frame


		TLatex latex;
		latex . SetNDC();
		latex . SetTextColor(kBlack);
		latex . SetTextSize(.75 * top);


		//----------------------------------------------------------
		// Single TLatex string, so the spacing does not depend on the canvas shape
		//----------------------------------------------------------
		TString label = "#font[61]{SUBMET}";
		if ( extra && extra[0] != '\0' ) label += TString::Format(" #scale[0.8]{#font[52]{%s}}", extra);

		latex . SetTextFont(42);
		latex . SetTextAlign(11); // left, bottom
		latex . DrawLatex(left, y, label);


		if ( npot > 0 )
		{
			latex . SetTextSize(.65 * top);
			latex . SetTextAlign(31); // right, bottom
			latex . DrawLatex(1. - right, y, FormatNPOT(npot));
		}


		gPad -> RedrawAxis();
	}
}



#endif // SUBMETSTYLE_H
