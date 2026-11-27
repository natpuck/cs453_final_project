#pragma once
#include "polyhedron.h"

class LIC
{
private:
	#define SQUARE_FLOW_FIELD_SZ	400
	#define DISCRETE_FILTER_SIZE	2048
	#define LOWPASS_FILTR_LENGTH	10.00000f
	#define LINE_SQUARE_CLIP_MAX	100000.0f
	#define VECTOR_COMPONENT_MIN	0.050000f
	int n_xres = 0, n_yres = 0;
	float *pVectr = NULL, *p_LUT0 = NULL, *p_LUT1 = NULL;
	unsigned char *pNoise = NULL, *pImage = NULL;
	Polyhedron* poly = NULL;
public:
	LIC(Polyhedron* p, int w, int h);
	~LIC();
	void FlowImagingLIC();
};
