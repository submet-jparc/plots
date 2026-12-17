////////////////////////////////////////////////////////////////////////////////
//
//   rootlogon.C for SUBMET analysis
//
//   How to use
// - recommend to create a symbolic link to your working directory.
//   ex) ln -s /data3/submet_exp/rootlogon.C YOUR_WORKING_DIR
//
//   Hoyong Jeong (hoyong5419@korea.ac.kr)
//
////////////////////////////////////////////////////////////////////////////////



//------------------------------------------------------------------------------
// Main macro
//------------------------------------------------------------------------------
{
	//----------------------------------------------------------
	// Check libsubmet
	//----------------------------------------------------------
	const char* env_libsubmet = gSystem -> Getenv("LIBSUBMETSYS");


	//----------------------------------------------------------
	// Constants
	//----------------------------------------------------------
	const double SamplingRate   = 8.2e6;
	const double ADCToV         = .28;
	const double VToADC         = 1. / .28;
	const double SampleToNs     = 10. / 8.2;
	const double NsToSample     = 8.2 / 10.;
	const double ADCSampleToVns = 2.8 / 8.2;
	const double VnsToADCSample = 8.2 / 2.8;


	//----------------------------------------------------------
	// Welcome message
	//----------------------------------------------------------
	std::cout << "\033[1;31m┌────────────────────────────────────────────┐"        << std::endl;
	std::cout <<           "│ rootlogon.C for SUBMET analysis activated. │"        << std::endl;
	std::cout <<           "└────────────────────────────────────────────┘\033[0m" << std::endl;
	if ( env_libsubmet )
	{
		std::cout << "\033[1;33m- Current env has libsubmet. Lib and include are loaded. Free to use it!\033[0m" << std::endl;
		//------------------------------------------------
		// Include path of libsubmet
		//------------------------------------------------
		char* inc = gSystem -> ExpandPathName("${LIBSUBMETSYS}/include");
		cout << "  \033[1;36mPATH \033[1;32m${LIBSUBMETSYS}/include \033[1;37m" << inc << "\033[0m" << endl;
		gInterpreter -> AddIncludePath(inc);
		delete [] inc;

		//------------------------------------------------
		// Load libsubmet
		//------------------------------------------------
		gSystem -> Load("libsubmet.so");
	}
	else
	{
		std::cout << "\033[1;33m- LIBSUBMETSYS is NOT defined. You may need \033[40;1;37msource /program/libsubmet/main/bin/libsubmet.sh\033[0m\033[1;33m?\033[0m" << std::endl;
	}
	std::cout << "\033[1;33m- List of defined constants\033[0m" << std::endl;
	std::cout << "  \033[1;31mconst \033[1;36mdouble \033[1;37mSamplingRate   \033[1;35m820M \033[0m" << std::endl;
	std::cout << "  \033[1;31mconst \033[1;36mdouble \033[1;37mADCToV         \033[1;35m0.28 \033[0m" << std::endl;
	std::cout << "  \033[1;31mconst \033[1;36mdouble \033[1;37mVToADC         \033[1;35m3.57 \033[0m" << std::endl;
	std::cout << "  \033[1;31mconst \033[1;36mdouble \033[1;37mSampleToNs     \033[1;35m1.22 \033[0m" << std::endl;
	std::cout << "  \033[1;31mconst \033[1;36mdouble \033[1;37mNsToSample     \033[1;35m0.82 \033[0m" << std::endl;
	std::cout << "  \033[1;31mconst \033[1;36mdouble \033[1;37mADCSampleToVns \033[1;35m0.34 \033[0m" << std::endl;
	std::cout << "  \033[1;31mconst \033[1;36mdouble \033[1;37mVnsToADCSample \033[1;35m2.93 \033[0m" << std::endl;
	std::cout << "\033[1;33m- List of defined functions\033[0m" << std::endl;
	std::cout << "  \033[1;36munsigned short int \033[1;32mGetTimeRegion(\033[1;36mdouble \033[1;37mpulse_time_is (sample), \033[1;36mdouble \033[1;37mtrg_delay = 36.3 (us)\033[0m)" << std::endl;
}


//------------------------------------------------------------------------------
// Functions
//------------------------------------------------------------------------------
unsigned short int GetTimeRegion(const double pulse_time_is, const double trg_delay = 36.3);



//------------------------------------------------------------------------------
//   The defintion of GetTimeRegion function.
//
//      init_time
//          ↓ 
//          ┌─┐   ┌─┐   ┌─┐   ┌─┐   ┌─┐   ┌─┐   ┌─┐   ┌─┐ 
//          │ │   │ │   │ │   │ │   │ │   │ │   │ │   │ │ 
//      ────┘ └───┘ └───┘ └───┘ └───┘ └───┘ └───┘ └───┘ └───────→ time (sample)
// Bunch     0     1     2     3     4     5     6     7
// Region 0  1  2  3  4  5  6  7  8  9 10 11 12 13 14 15 16
//
// The parameters have been obtained by measurment with 820 MHz speed full-scale DAQ boards.
// For example, time region 0 means pre-bunch.
//
//   Unit
// - pulse_time_is: sample
// - trg_delay    : us
//------------------------------------------------------------------------------
unsigned short int GetTimeRegion(const double pulse_time_is, const double trg_delay = 36.3)
{
	//----------------------------------------------------------
	// The begining of the first bunch
	//----------------------------------------------------------
	const double init_time = 29913. - 817.65 * trg_delay;


	//----------------------------------------------------------
	// The time interval between bunches
	//----------------------------------------------------------
	const double bunch_interval = 476.4;


	//----------------------------------------------------------
	// Bunch width as Gaussian sigma
	//----------------------------------------------------------
	const double bunch_width = 14.;
	const double n_width = 5. * bunch_width;


	//----------------------------------------------------------
	// Pre-bunch case
	//----------------------------------------------------------
	if ( pulse_time_is < init_time ) return 0;


	//----------------------------------------------------------
	// Bunch ID: from 0 to 7
	//----------------------------------------------------------
	const unsigned short int i_bunch = (unsigned short int) ((pulse_time_is - init_time) / bunch_interval);


	//----------------------------------------------------------
	// After-bunch case
	//----------------------------------------------------------
	if ( i_bunch > 7 ) return 16;


	//----------------------------------------------------------
	// Bunch range by given bunch ID
	//----------------------------------------------------------
	const double bunch_begin = init_time + bunch_interval * i_bunch             ;
	const double bunch_end   = init_time + bunch_interval * i_bunch + 2.*n_width;


	//----------------------------------------------------------
	// In-bunch
	//----------------------------------------------------------
	if ( pulse_time_is >= bunch_begin && pulse_time_is < bunch_end ) return 2 * i_bunch + 1;


	//----------------------------------------------------------
	// Inter-bunch
	//----------------------------------------------------------
	return 2 * i_bunch + 2;
}
