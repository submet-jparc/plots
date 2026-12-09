////////////////////////////////////////////////////////////////////////////////
///
///   waveform.C
///
///   A "good-looking" event, which includes a SPE pulse, has been selected.
/// This script draws the trace to present a representative waveform of the DAQ.
///
///   Usage: `root -q -b waveform.C`
///
////////////////////////////////////////////////////////////////////////////////



///-----------------------------------------------------------------------------
/// Import SUBMET style
///-----------------------------------------------------------------------------
#include "../SUBMETStyle.h"



void waveform()
{
	///-----------------------------------------------------------------------------
	/// Config
	///-----------------------------------------------------------------------------
	const unsigned short int sigStart =  100;
	const unsigned short int sigEnd   = 4000;
	const double eventNorm = 1. + sigEnd - sigStart;

	const double SamplingRate   = 2. * 1024 * 125.e6 / 312;
	const double ADCToV         = .28;
	const double VToADC         = 1. / ADCToV;
	const double SampleToNs     = 1.e9 / SamplingRate;
	const double NsToSample     = 1. / SampleToNs;
	const double ADCSampleToVns = ADCToV * SampleToNs;
	const double VnsToADCSample = VToADC * NsToSample;



	///-----------------------------------------------------------------------------
	/// Read data points
	///-----------------------------------------------------------------------------
	SUBMETDecoder* decoder = new SUBMETDecoder("sample.dat"); 
	decoder -> SetBoard(1);
	decoder -> SetMaxN(1);
	decoder -> SetCh(4);

	std::vector<unsigned short> times;
	std::vector<unsigned short> volts;


	//----------------------------------------------------------
	// Decode single event from raw data
	//----------------------------------------------------------
	decoder -> GetEvent_Notice_evtN(times, volts, 0);


	//----------------------------------------------------------
	// Initialize event
	//----------------------------------------------------------
	SUBMETEvent* event = new SUBMETEvent();
	event -> SetTimes(times);
	event -> SetVolts(volts);
	event -> SetRoi(sigStart, sigEnd);
	event -> SetRob(sigStart, sigEnd);
	event -> SetZCutABE(5.);
	event -> CalculateProperties();
	event -> FindPulses();


	///-----------------------------------------------------------------------------
	/// Visualize the event
	///-----------------------------------------------------------------------------
	//----------------------------------------------------------
	// Vector conversion. TGraph cannot deal with unsigned short int...
	//----------------------------------------------------------
	std::vector<double> times_converted(times . size(), 0);
	std::vector<double> volts_converted(volts . size(), 0);
	for ( unsigned short int i = 0; i < times . size(); i ++ )
	{
		times_converted[i] = SampleToNs * times . at(i);
		volts_converted[i] = ADCToV     * volts . at(i);
	}


	//----------------------------------------------------------
	// Load SUBMET style 
	//----------------------------------------------------------
	SUBMETStyle::SetSUBMETStyle();
	TCanvas* cwf = SUBMETStyle::MakeCanvas("cwf", false);


	//----------------------------------------------------------
	// Graph
	//----------------------------------------------------------
	TGraph* gr = new TGraph(times . size(), &times_converted[0], &volts_converted[0]);
	gr -> Draw("AL");


	//----------------------------------------------------------
	// Additional styling
	//----------------------------------------------------------
	gr -> SetTitle(";Time (ns);Voltage (mV)");
	gr -> SetLineColor(SUBMETStyle::Brick());
	SUBMETStyle::DrawLabels(-1, "");
	gr -> GetXaxis() -> SetLimits(0, 4950);
	gr -> GetHistogram() -> SetMinimum(   0.);
	gr -> GetHistogram() -> SetMaximum(ADCToV*4095);



	///-----------------------------------------------------------------------------
	/// Zoom in pulse
	///-----------------------------------------------------------------------------
	cwf -> Update();


	//----------------------------------------------------------
	// Pulse location, found by my eyes
	//----------------------------------------------------------
	const double t1 = 3620., t2 = 3740.;
	const double v1 = 1000., v2 = 1020.;


	//----------------------------------------------------------
	// Mark pulse location
	//----------------------------------------------------------
	TBox* box = new TBox(t1, v1, t2, v2);
	box -> SetFillStyle(0);
	box -> SetLineColor(SUBMETStyle::Teal());
	box -> SetLineStyle(2);
	box -> Draw();


	//----------------------------------------------------------
	// Get NDC coord of box's four vertices
	//----------------------------------------------------------
	const double uxmin = gPad -> GetUxmin(), uxmax = gPad -> GetUxmax();
	const double uymin = gPad -> GetUymin(), uymax = gPad -> GetUymax();
	const double L = gPad -> GetLeftMargin()  , R = gPad -> GetRightMargin();
	const double B = gPad -> GetBottomMargin(), T = gPad -> GetTopMargin();
	auto toNDCx = [&](double x) { return L + (x - uxmin) / (uxmax - uxmin) * (1. - L - R); };
	auto toNDCy = [&](double y) { return B + (y - uymin) / (uymax - uymin) * (1. - B - T); };
	const double bx1 = toNDCx(box -> GetX1()), bx2 = toNDCx(box -> GetX2());
	const double by1 = toNDCy(box -> GetY1()), by2 = toNDCy(box -> GetY2());


	//----------------------------------------------------------
	// Inset pad coord (NDC) (x1, y1, x2, y2)
	//----------------------------------------------------------
	const double px1 = .12, py1 = .15, px2 = .72, py2 = .6;
	const double mL  = .18, mB  = .18, mT  = .04, mR  = .04;


	//----------------------------------------------------------
	// Inset frame vertices
	//----------------------------------------------------------
	const double ix1 = px1 + mL * (px2 - px1);
	const double ix2 = px2 - mR * (px2 - px1);
	const double iy1 = py1 + mB * (py2 - py1);
	const double iy2 = py2 - mT * (py2 - py1);


	//----------------------------------------------------------
	// Draw segments 
	//----------------------------------------------------------
	TLine l;
	l . SetLineColor(SUBMETStyle::Teal());
	l . SetLineStyle(2);  // Dashed
	l . DrawLineNDC(bx1, by1, ix1, iy1);
	l . DrawLineNDC(bx2, by1, ix2, iy1);
	l . DrawLineNDC(bx1, by2, ix1, iy2);
	l . DrawLineNDC(bx2, by2, ix2, iy2);


	//----------------------------------------------------------
	// Draw inset pad
	//----------------------------------------------------------
	TPad* inset = new TPad("inset", "inset", px1, py1, px2, py2);
	inset -> SetFillStyle(4000); // transparent
	inset -> SetLeftMargin(.18);
	inset -> SetBottomMargin(.18);
	inset -> SetTopMargin(.04);
	inset -> SetRightMargin(.04);
	inset -> Draw();
	inset -> cd();


	//----------------------------------------------------------
	// Redraw the same graph at the pulse time region
	//----------------------------------------------------------
	TGraph* gz = (TGraph*) gr -> Clone("gz");
	gz -> SetTitle(";;");
	gz -> GetXaxis() -> SetRangeUser(t1, t2);
	gz -> GetYaxis() -> SetRangeUser(v1, v2);
	gz -> GetXaxis() -> SetLabelSize(.07);
	gz -> GetYaxis() -> SetLabelSize(.07);
	gz -> GetXaxis() -> SetNdivisions(505);
	gz -> GetYaxis() -> SetNdivisions(505);
	gz -> GetXaxis() -> SetTitleSize(0);
	gz -> GetYaxis() -> SetTitleSize(0);
	gz -> Draw("AL");



	///-----------------------------------------------------------------------------
	/// Save
	///-----------------------------------------------------------------------------
	cwf -> SaveAs("waveform.pdf");
	cwf -> SaveAs("waveform.png");



	///-----------------------------------------------------------------------------
	/// Print info
	///-----------------------------------------------------------------------------
	const double event_mean_abe = ADCToV * event -> GetMeanABE();
	const double event_rms_abe  = ADCToV * event -> GetRMSABE();

	SUBMETPulse* pulse = event -> GetPulse(0);
	const double pulse_time_is = SampleToNs * pulse -> GetISTime();

	cout << "event_mean_abe = " << event_mean_abe << " mV" << endl;
	cout << "event_rms_abe  = " << event_rms_abe  << " mV" << endl;
	cout << "pulse_time_is  = " << pulse_time_is  << " ns" << endl;



	///-----------------------------------------------------------------------------
	/// Finalize
	///-----------------------------------------------------------------------------
//	delete gz;
//	delete inset;
//	delete box;
//	delete gr;
//	delete cwf;
//	delete event;
//	delete decoder;


	return;
}
