#pragma once

class LIC
{
private:
	#define SQUARE_FLOW_FIELD_SZ	400
	#define DISCRETE_FILTER_SIZE	2048
	#define LOWPASS_FILTR_LENGTH	10.00000f
	#define LINE_SQUARE_CLIP_MAX	100000.0f
	#define VECTOR_COMPONENT_MIN	0.050000f
public:
	void FlowImagingLIC(int n_xres, int n_yres, float* pVectr,
		unsigned char* pNoise, unsigned char* pImage, float* p_LUT0,
		float* p_LUT1, float krnlen);
};
