#pragma once
#include "polyhedron.h"
#include "stb_image.h"
#include "stb_image_write.h"
#include <stdexcept>
#include <string>
#include "GL/freeglut.h"
#include <iostream>
#include <vector>
#include <algorithm>

class LIC
{
private:
	#define SQUARE_FLOW_FIELD_SZ	400
	#define DISCRETE_FILTER_SIZE	2048
	#define LOWPASS_FILTR_LENGTH	10.00000f
	#define LINE_SQUARE_CLIP_MAX	100000.0f
	#define VECTOR_COMPONENT_MIN	0.050000f
	int n_xres = 0, n_yres = 0;  // width and height
	static const int npn = 64;  // resolution of background pattern that produces fresh noise
	float scale = 4.0;	// scale factor for background pattern;
		// smaller value means more fine grain pattern
	float alpha = 8.0;  // blending factor
	float tmax;
	float dmax;	// max displacement of texture
	float *pVectr = NULL, *p_LUT0 = NULL, *p_LUT1 = NULL;
	unsigned char *pNoise = NULL, *pImage = NULL, *pixels = NULL;
	Polyhedron* poly = NULL;
public:
	LIC(Polyhedron* p, int w, int h);
	~LIC();
	void flowImagingLIC();
	void drawLIC();
};
