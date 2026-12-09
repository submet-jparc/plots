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
	gr -> SetTitle(";Time (ns);Amplitude (mV)");
	gr -> SetLineColor(SUBMETStyle::Brick());
	SUBMETStyle::DrawLabels(-1, "");
	gr -> GetXaxis() -> SetLimits(0, 4950);
	gr -> GetHistogram() -> SetMinimum(1000.);
	gr -> GetHistogram() -> SetMaximum(1020.);



	///-----------------------------------------------------------------------------
	/// Zoom in pulse
	///-----------------------------------------------------------------------------
	//----------------------------------------------------------
	// Pulse location, found by my eyes
	//----------------------------------------------------------
	const double t1 = 3620, t2 = 3740;


	//----------------------------------------------------------
	// Mark pulse location
	//----------------------------------------------------------
	cwf -> Update();
	TBox* box = new TBox(t1, gPad -> GetUymin(), t2, gPad -> GetUymax());
	box -> SetFillStyle(0);
	box -> SetLineColor(SUBMETStyle::Teal());
	box -> SetLineStyle(2);
	box -> Draw();


	//----------------------------------------------------------
	// Inset pad: NDC coord (x1, y1, x2, y2)
	//----------------------------------------------------------
	TPad* inset = new TPad("inset", "inset", .12, .15, .72, .6);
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
