/********************************************************************************
Project:      The Distributed Regression Model (DRM)
Filename:     Param.cpp
Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
Organization: Å Energi, www.ae.no

This software is released under the MIT license:
Copyright (c) <2027> <Å Energi, Bernt Viggo Matheussen>


Purpose:
Implements model parameter values, bounds, and parameter behavior.

********************************************************************************/
 
#include "Drm.h"

//------------------------------------------------------------------
//Param::Param() {
//	value   = -1.0*NUM_NOT_INITIALIZED;;
//	min     = -1.0*NUM_NOT_INITIALIZED;
//	max     = -1.0*NUM_NOT_INITIALIZED;
//	n_discrete_levels = NUM_NOT_INITIALIZED;
//	this->name = string(STR_NOT_INITIALIZED);
// }
//------------------------------------------------------------------
Param::Param(string name, double min, double max) {
	value   		  = -1.0*NUM_NOT_INITIALIZED;
	this->min         = min;
	this->max         = max;
	n_discrete_levels = NUM_NOT_INITIALIZED;
	this->name        = name;
 }
//------------------------------------------------------------------

//------------------------------------------------------------------
Param::~Param()  {
	this->rng = NULL;
}
//------------------------------------------------------------------

//------------------------------------------------------------------
size_t Param::GetIndexOfProb(double val) {

	if(n_discrete_levels == 0 || !std::isfinite(val) || !(max > min)) {
		fprintf(stderr, "ERROR: invalid probability bin input for parameter %s\n", name.c_str());
		exit(EXIT_FAILURE);
	}
	if(val < (min-0.000001)) { 
		printf("ERROR    val lower than min \n");
		printf("val= %.6f     min= %.6f     name=%s\n", val, min , name.c_str()   );
		printf("file: %s linenr: %d function: %s\n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
	}

	if(val > (max+0.000001)) { 
		printf("ERROR    val above max \n");
		printf("val= %.6f     max= %.6f     name=%s  \n", val, max, name.c_str()   );
		printf("file: %s linenr: %d function: %s\n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
	}

	if(val >= max) return n_discrete_levels - 1;
	double fraction = ((val-min)/(max-min)) * double(n_discrete_levels);
	return size_t(int(fraction));
	
}
//------------------------------------------------------------------
void Param::SetValueFrom01(double weight){
	double val = min + weight * (max - min);
	this->value = val;
}

//------------------------------------------------------------------
void Param::PrintPosterior() {
	for (size_t n = 0; n < this->n_discrete_levels; n++ ) {
		printf("%.4f ", posterior[n] );
	}
	printf("\n");
}
//------------------------------------------------------------------

//------------------------------------------------------------------
void Param::PrintProbabilites() {
	for (size_t n = 0; n < this->n_discrete_levels; n++ ) {
		printf("%.4f ", this->probability[n] );
	}
	printf("\n");
}
//------------------------------------------------------------------

//------------------------------------------------------------------
double Param::SampleValue( double ran1, double ran2 ) {

	int idx;

	if(min <  ( -1.0*NUM_NOT_INITIALIZED  + 2.0)  ) {
		printf("You have not set min values for parameter = %.4f\n", min);
		printf("file: %s linenr: %d function: %s\n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
	}

	if(max <  ( -1.0*NUM_NOT_INITIALIZED  + 2.0)  ) {
		printf("You have not set max values for parameter = %.4f\n", max);
		printf("file: %s linenr: %d function: %s\n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
	}

	if( n_discrete_levels > (NUM_NOT_INITIALIZED-2) ) {
		printf("You have forgotten to initialize n_discrete_levels = %lu\n", this->n_discrete_levels);
		printf("file: %s linenr: %d function: %s\n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
	}

	
	// Find index of class/level based on accumulated probabilities.
	double sum_prob = 0.0; 
	idx = -9;

	for (size_t n = 0; n < this->n_discrete_levels; n++ ) {
		sum_prob += probability[n];
		if(ran1 < sum_prob) {
			idx = n;
			break;
		}
	}

	sum_prob = 0.0; 
	for (size_t n = 0; n < this->n_discrete_levels; n++ ) {
		sum_prob += probability[n];
		if(!std::isfinite(probability[n]) || probability[n] <= 0.0) {
			printf("There is something wrong with the probabilities %.5f \n", probability[n]);
			printf("file: %s linenr: %d function: %s\n", __FILE__ , __LINE__, __FUNCTION__ );
			exit(EXIT_FAILURE);
		}
	}

	if(sum_prob < 0.999999) {
		printf("sum_prob= %.3f\n", sum_prob);
		printf("You have forgotten to initialize probabilities \n");
		printf("file: %s linenr: %d function: %s\n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
	}

	double limit_min;
	double limit_max;

	if(idx < 0) {
		printf("ERROR: We have not found a correct idx = %d\n", idx);
		printf("file: %s linenr: %d function: %s\n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
	} 

	if(idx < int(this->n_discrete_levels-1) ) {
		limit_min = prob_values[idx];
		limit_max = prob_values[idx+1];
	} 
	else {
		limit_min = prob_values[idx];
		limit_max = max;
	}

	double new_value = limit_min +  (limit_max - limit_min)*ran2;

	if( new_value <  min || new_value > max ) {
		cout << "ERROR:   HOUSTON - we have a problem. This should not happen \n";
		printf("new_value = %.5f\n", new_value );

		printf("min = %.5f\n", min);
		printf("max = %.5f\n", max) ;

		printf("ran1 = %.5f\n", ran1); 
		printf("ran2 = %.5f\n", ran2);

		printf("limit_min = %.5f\n", limit_min);
		printf("limit_max = %.5f\n", limit_max);

		printf("file: %s linenr: %d function: %s\n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
	}

	this->value = new_value;
    return new_value;
};
//------------------------------------------------------------------

//------------------------------------------------------------------
void Param::InitProbabilites() {

	if (this->n_discrete_levels > (MAX_DISCRETE_LEVELS-1)  || this->n_discrete_levels < 0 ) {
		cout << "ERROR:     n_discrete_levels > (MAX_DISCRETE_LEVELS-1)  Did you forget to initialize? \n ";
		printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
	}

	for (size_t n = 0; n < this->n_discrete_levels; n++ ) {
		probability[n] = 1.0 / double(this->n_discrete_levels);
		prob_values[n] = this->min + n*(max - min )/double(this->n_discrete_levels);

		// We use this array to update the probability after sampling and simulation. 
		// We never want to exclude parts of the parameterspace, so we always have positive probabilities. 
		// We will save the KGE values in here before normalization. 
		posterior[n]  = 0.2;
		
		// printf("prob= %.5f \n", probability[n] );
	}
};
//------------------------------------------------------------------






