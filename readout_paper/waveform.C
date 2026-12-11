////////////////////////////////////////////////////////////////////////////////
///
///   waveform.C
///
///   A "good-looking" event, which includes a SPE pulse, has been selected.
/// This script draws the trace to present a representative waveform of the DAQ.
///
/// - Data source
///   exp 6, run 11, board 7, channel 4, event 52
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


	//----------------------------------------------------------
	// Evaluate properties
	//----------------------------------------------------------
	event -> CalculateProperties();
	event -> FindPulses();

	const double event_mean_abe = ADCToV * event -> GetMeanABE();
	const double event_rms_abe  = ADCToV * event -> GetRMSABE();

	SUBMETPulse* pulse = event -> GetPulse(0);
	const double pulse_time_is = SampleToNs * pulse -> GetISTime();



	///-----------------------------------------------------------------------------
	/// Visualize the event
	///-----------------------------------------------------------------------------
	//----------------------------------------------------------
	// Vector conversion. TGraph cannot deal with unsigned short int...
	//----------------------------------------------------------
	std::vector<double> times_converted(times . size(), 0.);
	std::vector<double> volts_converted(volts . size(), 0.);
	for ( unsigned short int i = 0; i < times . size(); i ++ )
	{
		times_converted[i] = SampleToNs * times . at(i);
		volts_converted[i] = ADCToV     * volts . at(i) - event_mean_abe;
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
	gr -> SetMarkerColor(SUBMETStyle::Brick());
	gr -> SetMarkerSize(.5);
	gr -> SetMarkerStyle(21);
	SUBMETStyle::DrawLabels(-1, "");
	gr -> GetXaxis() -> SetLimits(0, 4950);
	gr -> GetHistogram() -> SetMinimum(            0. - event_mean_abe);
	gr -> GetHistogram() -> SetMaximum(ADCToV * 4095. - event_mean_abe);



	///-----------------------------------------------------------------------------
	/// Zoom 1: voltage
	///-----------------------------------------------------------------------------
	cwf -> Update();



	//----------------------------------------------------------
	// Pulse location, found by my eyes
	//----------------------------------------------------------
	const double t11 =    0., t12 = 4950.;
	const double v11 = - 15., v12 =    5.;


	//----------------------------------------------------------
	// Mark pulse location
	//----------------------------------------------------------
	TBox* box1 = new TBox(t11, v11, t12, v12);
	box1 -> SetFillStyle(0);
	box1 -> SetLineColor(SUBMETStyle::Teal());
	box1 -> SetLineStyle(2);
	box1 -> Draw();


	//----------------------------------------------------------
	// Get NDC coord of box1's four vertices
	//----------------------------------------------------------
	const double uxmin1 = gPad -> GetUxmin(), uxmax1 = gPad -> GetUxmax();
	const double uymin1 = gPad -> GetUymin(), uymax1 = gPad -> GetUymax();
	const double L1 = gPad -> GetLeftMargin()  , R1 = gPad -> GetRightMargin();
	const double B1 = gPad -> GetBottomMargin(), T1 = gPad -> GetTopMargin();
	auto toNDCx1 = [&](double x) { return L1 + (x - uxmin1) / (uxmax1 - uxmin1) * (1. - L1 - R1); };
	auto toNDCy1 = [&](double y) { return B1 + (y - uymin1) / (uymax1 - uymin1) * (1. - B1 - T1); };
	const double bx11 = toNDCx1(box1 -> GetX1()), bx12 = toNDCx1(box1 -> GetX2());
	const double by11 = toNDCy1(box1 -> GetY1()), by12 = toNDCy1(box1 -> GetY2());


	//----------------------------------------------------------
	// Inset pad coord (NDC) (x1, y1, x2, y2)
	//----------------------------------------------------------
	const double mL   = .18, mB   = .18, mT   = .04, mR   = .04;
	const double px11 = .15, py11 = .15, px12 = .95, py12 = .80;


	//----------------------------------------------------------
	// Inset frame vertices
	//----------------------------------------------------------
	const double ix11 = px11 + mL * (px12 - px11);
	const double ix12 = px12 - mR * (px12 - px11);
	const double iy11 = py11 + mB * (py12 - py11);
	const double iy12 = py12 - mT * (py12 - py11);


	//----------------------------------------------------------
	// Draw segments 
	//----------------------------------------------------------
	TLine l;
	l . SetLineColor(SUBMETStyle::Teal());
	l . SetLineStyle(2);  // Dashed
	l . DrawLineNDC(bx11, by11, ix11, iy11);
	l . DrawLineNDC(bx12, by11, ix12, iy11);
	l . DrawLineNDC(bx11, by12, ix11, iy12);
	l . DrawLineNDC(bx12, by12, ix12, iy12);


	//----------------------------------------------------------
	// Draw inset pad
	//----------------------------------------------------------
	TPad* inset1 = new TPad("inset1", "inset1", px11, py11, px12, py12);
	inset1 -> SetFillStyle(4000); // transparent
	inset1 -> SetLeftMargin(.18);
	inset1 -> SetBottomMargin(.18);
	inset1 -> SetTopMargin(.04);
	inset1 -> SetRightMargin(.04);
	inset1 -> Draw();
	inset1 -> cd();


	//----------------------------------------------------------
	// Redraw the same graph at the pulse time region
	//----------------------------------------------------------
	TGraph* gz1 = (TGraph*) gr -> Clone("gz1");
	gz1 -> SetTitle(";;");
	gz1 -> GetXaxis() -> SetRangeUser(t11, t12);
	gz1 -> GetYaxis() -> SetRangeUser(v11, v12);
	gz1 -> GetXaxis() -> SetLabelSize(.07);
	gz1 -> GetYaxis() -> SetLabelSize(.07);
	gz1 -> GetXaxis() -> SetNdivisions(505);
	gz1 -> GetYaxis() -> SetNdivisions(505);
	gz1 -> GetXaxis() -> SetTitleSize(0);
	gz1 -> GetYaxis() -> SetTitleSize(0);
	gz1 -> Draw("AL");



	///-----------------------------------------------------------------------------
	/// Zoom 2: time
	///-----------------------------------------------------------------------------
	cwf -> Update();



	//----------------------------------------------------------
	// Pulse location, found by my eyes
	//----------------------------------------------------------
	const double t21 = 3645., t22 = 3705.;
	const double v21 =  - 7., v22 =    2.;


	//----------------------------------------------------------
	// Mark pulse location
	//----------------------------------------------------------
	TBox* box2 = new TBox(t21, v21, t22, v22);
	box2 -> SetFillStyle(0);
	box2 -> SetLineColor(SUBMETStyle::Teal());
	box2 -> SetLineStyle(2);
	box2 -> Draw();


	//----------------------------------------------------------
	// Get NDC coord of box's four vertices
	//----------------------------------------------------------
	const double uxmin2 = gPad -> GetUxmin(), uxmax2 = gPad -> GetUxmax();
	const double uymin2 = gPad -> GetUymin(), uymax2 = gPad -> GetUymax();
	const double L2 = gPad -> GetLeftMargin()  , R2 = gPad -> GetRightMargin();
	const double B2 = gPad -> GetBottomMargin(), T2 = gPad -> GetTopMargin();
	auto toNDCx2 = [&](double x) { return L2 + (x - uxmin2) / (uxmax2 - uxmin2) * (1. - L2 - R2); };
	auto toNDCy2 = [&](double y) { return B2 + (y - uymin2) / (uymax2 - uymin2) * (1. - B2 - T2); };
	const double bx21 = toNDCx2(box2 -> GetX1()), bx22 = toNDCx2(box2 -> GetX2());
	const double by21 = toNDCy2(box2 -> GetY1()), by22 = toNDCy2(box2 -> GetY2());


	//----------------------------------------------------------
	// Inset pad coord (NDC) (x1, y1, x2, y2)
	//----------------------------------------------------------
	const double px21 = .15, py21 = .15, px22 = .7, py22 = .7;


	//----------------------------------------------------------
	// Inset frame vertices
	//----------------------------------------------------------
	const double ix21 = px21 + mL * (px22 - px21);
	const double ix22 = px22 - mR * (px22 - px21);
	const double iy21 = py21 + mB * (py22 - py21);
	const double iy22 = py22 - mT * (py22 - py21);


	//----------------------------------------------------------
	// Draw segments 
	//----------------------------------------------------------
	l . DrawLineNDC(bx21, by21, ix21, iy21);
	l . DrawLineNDC(bx22, by21, ix22, iy21);
	l . DrawLineNDC(bx21, by22, ix21, iy22);
	l . DrawLineNDC(bx22, by22, ix22, iy22);


	//----------------------------------------------------------
	// Draw inset pad
	//----------------------------------------------------------
	TPad* inset2 = new TPad("inset2", "inset2", px21, py21, px22, py22);
	inset2 -> SetFillStyle(4000); // transparent
	inset2 -> SetLeftMargin(.18);
	inset2 -> SetBottomMargin(.18);
	inset2 -> SetTopMargin(.04);
	inset2 -> SetRightMargin(.04);
	inset2 -> Draw();
	inset2 -> cd();


	//----------------------------------------------------------
	// Redraw the same graph at the pulse time region
	//----------------------------------------------------------
	TGraph* gz2 = (TGraph*) gr -> Clone("gz2");
	gz2 -> SetTitle(";;");
	gz2 -> GetXaxis() -> SetRangeUser(t21, t22);
	gz2 -> GetYaxis() -> SetRangeUser(v21, v22);
	gz2 -> GetXaxis() -> SetLabelSize(.07);
	gz2 -> GetYaxis() -> SetLabelSize(.07);
	gz2 -> GetXaxis() -> SetNdivisions(505);
	gz2 -> GetYaxis() -> SetNdivisions(505);
	gz2 -> GetXaxis() -> SetTitleSize(0);
	gz2 -> GetYaxis() -> SetTitleSize(0);
	gz2 -> Draw("ALP");



	///-----------------------------------------------------------------------------
	/// Write down (a), (b) and (c) on each pad
	///-----------------------------------------------------------------------------
	TLatex tex;
	tex . SetNDC();
	tex . SetTextFont(42);
	tex . SetTextAlign(13);   // Left-up


	//----------------------------------------------------------
	// (a) Main pad
	//----------------------------------------------------------
	cwf -> cd();
	tex . SetTextSize(.05);
	tex . DrawLatex(gPad -> GetLeftMargin() + .03, 1. - gPad -> GetTopMargin() - .03, "(a)");


	//----------------------------------------------------------
	// (b) inset1 pad
	//----------------------------------------------------------
	inset1 -> cd();
	tex . SetTextSize(.08);
	tex . DrawLatex(inset1 -> GetLeftMargin() + .04, 1. - inset1 -> GetTopMargin() - .04, "(b)");


	//----------------------------------------------------------
	// (c) inset2 pad
	//----------------------------------------------------------
	inset2 -> cd();
	tex . SetTextSize(.15);
	tex . DrawLatex(inset2 -> GetLeftMargin() + .04, inset2 -> GetBottomMargin() + .24, "(c)");



	///-----------------------------------------------------------------------------
	/// Save
	///-----------------------------------------------------------------------------
	cwf -> SaveAs("waveform.pdf");
	cwf -> SaveAs("waveform.png");



	///-----------------------------------------------------------------------------
	/// Print info
	///-----------------------------------------------------------------------------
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
