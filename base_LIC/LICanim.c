////////////////////////////////////////////////////////////////////////////
///		     Line Integral Convolution for Flow Visualization			///
///		    Animated version (periodic, phase-shifted kernel)			///
///----------------------------------------------------------------------///
///  Based on MiniLIC.c by Zhanping Liu (Mississippi State University,   ///
///  VAIL / ERC), which implements the algorithm of Cabral & Leedom,     ///
///  "Imaging Vector Fields Using Line Integral Convolution",            ///
///  Proceedings of ACM SigGraph 93, pp. 263-270, 1993.                  ///
///                                                                      ///
///  Original notice: Permission to use, copy, modify, distribute and    ///
///  sell this code for any purpose is hereby granted without fee,       ///
///  provided that the above notice appears in all copies and that both  ///
///  that notice and this permission appear in supporting documentation. ///
///  The developer of this code makes no representations about the       ///
///  suitability of this code for any purpose. It is provided "as is"    ///
///  without express or implied warranty.                                ///
////////////////////////////////////////////////////////////////////////////

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stddef.h>



#define  SQUARE_FLOW_FIELD_SZ	400			/// image width in pixels (height follows the lattice aspect ratio)
#define	 DISCRETE_FILTER_SIZE	2048
#ifndef LOWPASS_FILTR_LENGTH
#define  LOWPASS_FILTR_LENGTH	40.00000f		/// half-length of the kernel window, in pixels
#endif
#define	 LINE_SQUARE_CLIP_MAX	100000.0f
#define	 VECTOR_COMPONENT_MIN   0.050000f

/// animation parameters
#ifndef NUM_FRAMES
#define  NUM_FRAMES				32
#endif			/// frames per loop (phase advances 2*pi/NUM_FRAMES per frame)
#ifndef RIPPLE_WAVELENGTH
#define  RIPPLE_WAVELENGTH		12.0f		/// wavelength of the cosine ripple along a streamline, in pixels
#endif
#ifndef NOISE_CELL
#define  NOISE_CELL				1			/// size of one noise "grain" in pixels (1 = per-pixel white noise)
#endif
#ifndef TARGET_STD
#define  TARGET_STD				55.0f		/// desired std-dev of output gray levels (contrast), calibrated on frame 0
#endif
#ifndef FIRST_PASS_LENGTH
#define  FIRST_PASS_LENGTH		8.0f		/// kernel length of the static pre-pass that makes the noise streamline-coherent (0 = skip it)
#endif
#ifndef FIRST_PASS_STD
#define  FIRST_PASS_STD			60.0f		/// contrast the pre-pass output is stretched to before it becomes the 2nd-pass input
#endif
#ifndef COLOR_BY_MAGNITUDE
#define  COLOR_BY_MAGNITUDE		1			/// 1 = tint the LIC image by vector magnitude (blue = slow ... red = fast), 0 = plain gray
#endif
#ifndef COLOR_GAIN
#define  COLOR_GAIN				1.1f		/// brightness of the color: LIC gray level (0..1) * gain, clipped to 1 (higher = lighter, thinner dark lines)
#endif
#ifndef COLOR_RAMP_START
#define  COLOR_RAMP_START		0.20f		/// where on the blue-to-red ramp the lowest magnitude starts: 0 = the very dark blue of the full jet ramp, 0.125 = pure blue, larger = lighter, bluer-cyan
#endif
#ifndef COLOR_CLIP_PERCENT
#define  COLOR_CLIP_PERCENT		1.0f		/// the color range ignores this percentage of the lowest and of the highest magnitudes (0 = exact min..max)
#endif

/// sparse-noise LIC and OLIC parameters (lengths in pixels)
#ifndef SPARSE_DENSITY
#define  SPARSE_DENSITY			0.04f		/// fraction of pixels that carry a bright dot in the sparse noise
#endif
#ifndef SPARSE_KERNEL_LENGTH
#define  SPARSE_KERNEL_LENGTH	20.0f		/// half-length of the (symmetric, rippled) kernel used for sparse-noise LIC
#endif
#ifndef SPARSE_RIPPLE_WAVELENGTH
#define  SPARSE_RIPPLE_WAVELENGTH	12.0f	/// ripple wavelength for sparse-noise LIC
#endif
#ifndef OLIC_KERNEL_LENGTH
#define  OLIC_KERNEL_LENGTH		36.0f		/// length of the one-sided OLIC kernel: how far along the flow a dot's comets can appear
#endif
#ifndef OLIC_RAMP_PERIOD
#define  OLIC_RAMP_PERIOD		12.0f		/// spacing of the comets that trail along the flow from each dot (kernel length / period = comets per dot)
#endif
#ifndef SPARSE_RIPPLE_DEPTH
#define  SPARSE_RIPPLE_DEPTH	0.6f		/// 1 = ripple goes all the way to zero (beaded lines); smaller = smoother lines, subtler motion
#endif
#ifndef SPARSE_WHITE_PERCENT
#define  SPARSE_WHITE_PERCENT	95.0f		/// the raw value at this percentile (frame 0) is mapped to full brightness
#endif
#ifndef SPARSE_COLOR_GAIN
#define  SPARSE_COLOR_GAIN		1.1f		/// like COLOR_GAIN, for the two sparse-noise images
#endif
#ifndef SPARSE_DOT_SIGMA
#define  SPARSE_DOT_SIGMA		0.0f		/// 0 = one-pixel dots; > 0 = soft round dots with this Gaussian radius in pixels (wider, cleaner comets)
#endif
#ifndef OLIC_RAMP_POWER
#define  OLIC_RAMP_POWER		1.5f		/// comet shape (1 - u)^power: 1 = linear taper, larger = brighter head, shorter visible tail
#endif
#ifndef OLIC_COMET_LENGTH
#define  OLIC_COMET_LENGTH		10.0f		/// length of each comet; shorter than the period leaves a black gap between comets (= period: continuous sawtooth)
#endif
#ifndef OLIC_DENSITY
#define  OLIC_DENSITY			0.007f		/// OLIC has its own sparse noise: fraction of pixels that carry a dot (each dot leaves several comets, see OLIC_RAMP_PERIOD)
#endif
#ifndef OLIC_DOT_SIGMA
#define  OLIC_DOT_SIGMA			0.7f		/// Gaussian radius of the OLIC dots in pixels: soft round dots make clean, wide comets (0 = single pixels)
#endif
#ifndef OLIC_WINDOW_FADE
#define  OLIC_WINDOW_FADE		6.0f		/// window is flat except for a cosine fade-in/out of this length at each end, so comets glide in and out (0 = half-Hanning over the whole kernel)
#endif
#ifndef OLIC_WHITE_PERCENT
#define  OLIC_WHITE_PERCENT		98.0f		/// like SPARSE_WHITE_PERCENT, for OLIC only
#endif
#ifndef OLIC_COLOR_GAIN
#define  OLIC_COLOR_GAIN		1.1f		/// like SPARSE_COLOR_GAIN, for OLIC only
#endif
#define  PI_F					3.14159265358979f


/// a regular lattice of 2D vectors read from a PLY file
typedef struct
{
	int      nx, ny;				/// number of lattice points along x and y
	double   x0, x1, y0, y1;		/// extent of the lattice in world coordinates
	double*  vx;					/// vx[iy * nx + ix]  (ix, iy counted upward from x0, y0)
	double*  vy;
} VecLattice;

typedef enum  {  MODE_LIC,  MODE_SPARSE_LIC,  MODE_OLIC  }  LicMode;

/// everything the three renderers share
typedef struct
{
	int				n_xres, n_yres;
	float*			pVectr;				/// normalized vector field (image space)
	unsigned char*	pColor;				/// per-pixel base color (from the vector magnitude)
	unsigned char*	pNoiseWhite;		/// dense white noise
	unsigned char*	pNoiseSparse;		/// sparse noise for sparse-noise LIC
	unsigned char*	pNoiseOlic;			/// sparse noise for OLIC (its own density and dot size)
	const char*		outPrefix;
	float*			p_LUT0;				/// work buffers
	float*			p_LUT1;
	float*			pFloat;
	unsigned char*	pTex;
	unsigned char*	pImage;
	unsigned char*	pRGB;
} LicContext;

void     RenderAnimation(LicContext*  c,  LicMode  mode,  const char*  tag);
int      LoadPLYField(const char*  f_name,  VecLattice*  pLat);
void     ResampleLattice(const VecLattice*  pLat,  int  n_xres,  int  n_yres,  float*  pVectr);
void	 NormalizVectrs(int  n_xres,  int     n_yres,  float*   pVectr);
void     GenBoxFiltrLUT(int  LUTsiz,  float*  p_LUT0,  float*  p_LUT1);
void     GenRampFiltrLUT(int  LUTsiz,  float*  p_LUT0,  float*  p_LUT1,  float  krnlen,  float  period,  float  phaseFrac);
void     MakeSparseNoise(int  n_xres,  int  n_yres,  unsigned char*  pNoise,  float  density,  float  sigma);
float    HighPercentile(int  n,  float*  pData,  float  percent);
void	 QuantizeSparse(int  n_pix,  float*  pFloat,  unsigned char*  pImage,  float  gain);
void     GenRippleFiltrLUT(int  LUTsiz,  float*  p_LUT0,  float*  p_LUT1,  float  krnlen,  float  wavelen,  float  phase,  float  depth);
void     MakeWhiteNoise(int  n_xres,  int     n_yres,  unsigned char*  pNoise);
void	 FlowImagingLIC(int  n_xres,  int     n_yres,  float*   pVectr,   unsigned char*  pNoise,
		float*  pFloat,  float*  p_LUT0,  float*  p_LUT1,  float  krnlen,  float  normW);
void	 QuantizeImage(int  n_pix,  float*  pFloat,  unsigned char*  pImage,  float  mean,  float  gain);
void	 ComputeMagnitudes(int  n_pix,  float*  pVectr,  float*  pMag);
void	 MakeMagnitudeColors(int  n_pix,  float*  pMag,  unsigned char*  pColor);
void	 ColorizeImage(int  n_pix,  unsigned char*  pImage,  unsigned char*  pColor,  unsigned char*  pRGB,  float  colorGain);
void 	 WriteImage2PPM(int  n_xres,  int     n_yres,  unsigned char*  pRGB,       char*  f_name);


int	main(int argc, char** argv)
{
	char			outPrefix[256];
	int				n_xres = SQUARE_FLOW_FIELD_SZ;
	int				n_yres = SQUARE_FLOW_FIELD_SZ;
	float*			pVectr = NULL;
	VecLattice		lat;

	if(argc != 2)
	{
		printf("usage: %s field.ply\n", argv[0]);
		printf("writes out/<field>_lic_000.ppm ..., out/<field>_sparse_000.ppm ..., out/<field>_olic_000.ppm ...\n");
		printf("(the out/ directory must exist)\n");
		return 1;
	}

	/// output prefix = "out/" + input file name without its directory and extension
	{
		const char*  base = argv[1];
		for(const char*  p = argv[1];  *p != '\0';  p ++)  if(*p == '/' || *p == '\\')  base = p + 1;
		snprintf(outPrefix, sizeof(outPrefix), "out/%s", base);
		char*  dot = strrchr(outPrefix + 4, '.');
		if(dot != NULL)  *dot = '\0';
	}

	if(LoadPLYField(argv[1], &lat) != 0)  return 1;
	n_yres = (int)( n_xres * (lat.y1 - lat.y0) / (lat.x1 - lat.x0) + 0.5 );
	printf("%s: %d x %d lattice, x in [%g, %g], y in [%g, %g]  ->  %d x %d image\n",
		argv[1], lat.nx, lat.ny, lat.x0, lat.x1, lat.y0, lat.y1, n_xres, n_yres);

	/// stop right away if the output directory is missing (or not writable), instead of failing silently on every frame
	{
		char  probe[300];
		snprintf(probe, sizeof(probe), "%s_lic_000.ppm", outPrefix);
		FILE*  fp = fopen(probe, "wb");
		if(fp == NULL)
		{
			printf("Can't write %s  --  does the out/ directory exist?\n", probe);
			free(lat.vx);  free(lat.vy);
			return 1;
		}
		fclose(fp);  remove(probe);
	}

	pVectr = (float*) malloc( sizeof(float) * n_xres * n_yres * 2 );
	ResampleLattice(&lat, n_xres, n_yres, pVectr);
	free(lat.vx);  free(lat.vy);

	int				n_pix  = n_xres * n_yres;
	float*			pMag   = (float*		 ) malloc( sizeof(float        ) * n_pix     );
	LicContext		ctx;

	ctx.n_xres = n_xres;  ctx.n_yres = n_yres;  ctx.pVectr = pVectr;  ctx.outPrefix = outPrefix;
	ctx.pColor       = (unsigned char* ) malloc( sizeof(unsigned char) * n_pix * 3 );
	ctx.pNoiseWhite  = (unsigned char* ) malloc( sizeof(unsigned char) * n_pix     );
	ctx.pNoiseSparse = (unsigned char* ) malloc( sizeof(unsigned char) * n_pix     );
	ctx.pNoiseOlic   = (unsigned char* ) malloc( sizeof(unsigned char) * n_pix     );
	ctx.p_LUT0       = (float*		   ) malloc( sizeof(float        ) * DISCRETE_FILTER_SIZE);
	ctx.p_LUT1       = (float*		   ) malloc( sizeof(float        ) * DISCRETE_FILTER_SIZE);
	ctx.pFloat       = (float*		   ) malloc( sizeof(float        ) * n_pix     );
	ctx.pTex         = (unsigned char* ) malloc( sizeof(unsigned char) * n_pix     );
	ctx.pImage       = (unsigned char* ) malloc( sizeof(unsigned char) * n_pix     );
	ctx.pRGB         = (unsigned char* ) malloc( sizeof(unsigned char) * n_pix * 3 );

	/// vector magnitudes must be taken BEFORE the vectors are normalized; the colors are the same for every frame
	ComputeMagnitudes(n_pix, pVectr, pMag);
	MakeMagnitudeColors(n_pix, pMag, ctx.pColor);

	/// the vector field and the noise textures are fixed for all three animations
	NormalizVectrs(n_xres, n_yres, pVectr);
	MakeWhiteNoise (n_xres, n_yres, ctx.pNoiseWhite);
	MakeSparseNoise(n_xres, n_yres, ctx.pNoiseSparse, SPARSE_DENSITY, SPARSE_DOT_SIGMA);
	MakeSparseNoise(n_xres, n_yres, ctx.pNoiseOlic,   OLIC_DENSITY,   OLIC_DOT_SIGMA);

	RenderAnimation(&ctx, MODE_LIC,        "lic");
	RenderAnimation(&ctx, MODE_SPARSE_LIC, "sparse");
	RenderAnimation(&ctx, MODE_OLIC,       "olic");

	free(pVectr);  free(pMag);  free(ctx.pColor);  free(ctx.pNoiseWhite);  free(ctx.pNoiseSparse);  free(ctx.pNoiseOlic);
	free(ctx.p_LUT0);  free(ctx.p_LUT1);  free(ctx.pFloat);  free(ctx.pTex);  free(ctx.pImage);  free(ctx.pRGB);
	return 0;
}


///		render one animated image sequence (NUM_FRAMES frames) in the given mode     ///
///		MODE_LIC        dense white noise, windowed cosine-ripple kernel, optional static first pass     ///
///		MODE_SPARSE_LIC sparse noise, the same kind of rippled symmetric kernel                          ///
///		MODE_OLIC       its own soft-dot sparse noise, one-sided comet kernel (oriented "comets")        ///
void	RenderAnimation(LicContext*  c,  LicMode  mode,  const char*  tag)
{
	int				n_xres = c->n_xres,  n_yres = c->n_yres,  n_pix = n_xres * n_yres;
	float			krnlen = (mode == MODE_LIC) ? LOWPASS_FILTR_LENGTH : ( (mode == MODE_SPARSE_LIC) ? SPARSE_KERNEL_LENGTH : OLIC_KERNEL_LENGTH );
	float			colorGain = (mode == MODE_LIC) ? COLOR_GAIN : ( (mode == MODE_OLIC) ? OLIC_COLOR_GAIN : SPARSE_COLOR_GAIN );
	float			whitePct  = (mode == MODE_OLIC) ? OLIC_WHITE_PERCENT : SPARSE_WHITE_PERCENT;
	float			mean = 127.5f,  gain = 1.0f;
	unsigned char*	pTex = (mode == MODE_OLIC) ? c->pNoiseOlic : c->pNoiseSparse;
	char			f_name[300];

	if(mode == MODE_LIC)
	{
		/// PASS 1 (static, done once): short box-filter LIC of the white noise. Its output is noise that is already
		/// smeared along the streamlines, and that becomes the input texture of the animated pass below.
		pTex = c->pTex;
		memcpy(pTex, c->pNoiseWhite, n_pix);
		if(FIRST_PASS_LENGTH > 0.0f)
		{
			double  sum = 0.0,  sum2 = 0.0;

			GenBoxFiltrLUT(DISCRETE_FILTER_SIZE, c->p_LUT0, c->p_LUT1);
			FlowImagingLIC(n_xres, n_yres, c->pVectr, c->pNoiseWhite, c->pFloat, c->p_LUT0, c->p_LUT1, FIRST_PASS_LENGTH, 0.0f);

			for(int  k = 0;  k < n_pix;  k ++)  {  sum += c->pFloat[k];  sum2 += (double)c->pFloat[k] * c->pFloat[k];  }
			float  m1 = (float)(sum / n_pix);
			float  s1 = (float)sqrt(sum2 / n_pix - (double)m1 * m1);
			QuantizeImage(n_pix, c->pFloat, pTex, m1, (s1 > 0.0f) ? FIRST_PASS_STD / s1 : 1.0f);	/// re-stretch the contrast that averaging removed
		}
	}

	/// PASS 2 (animated, once per frame): only the filter changes from frame to frame
	for(int  frame = 0;  frame < NUM_FRAMES;  frame ++)
	{
		float  frac = (float) frame / NUM_FRAMES;			/// fraction of one loop
		float  normW = 0.0f;								/// 0 = normalize by the weight actually collected (dense LIC)

		if     (mode == MODE_LIC)         GenRippleFiltrLUT(DISCRETE_FILTER_SIZE, c->p_LUT0, c->p_LUT1, krnlen, RIPPLE_WAVELENGTH,        2.0f * PI_F * frac, 1.0f);
		else if(mode == MODE_SPARSE_LIC)  GenRippleFiltrLUT(DISCRETE_FILTER_SIZE, c->p_LUT0, c->p_LUT1, krnlen, SPARSE_RIPPLE_WAVELENGTH, 2.0f * PI_F * frac, SPARSE_RIPPLE_DEPTH);
		else                              GenRampFiltrLUT  (DISCRETE_FILTER_SIZE, c->p_LUT0, c->p_LUT1, krnlen, OLIC_RAMP_PERIOD,         frac);

		/// with sparse noise most of the kernel sees black, so divide by the FULL kernel weight, not by what a
		/// (possibly truncated) streamline collected; otherwise a lone dot near a boundary would blow up
		if(mode != MODE_LIC)  normW = c->p_LUT0[DISCRETE_FILTER_SIZE - 1] + c->p_LUT1[DISCRETE_FILTER_SIZE - 1];

		FlowImagingLIC(n_xres, n_yres, c->pVectr, pTex, c->pFloat, c->p_LUT0, c->p_LUT1, krnlen, normW);

		/// calibrate the contrast mapping ONCE (on frame 0) and reuse it for every frame, so brightness does not pulse
		if(frame == 0)
		{
			if(mode == MODE_LIC)
			{
				double  sum = 0.0,  sum2 = 0.0;
				for(int  k = 0;  k < n_pix;  k ++)  {  sum += c->pFloat[k];  sum2 += (double)c->pFloat[k] * c->pFloat[k];  }
				mean = (float)(sum / n_pix);
				float  std = (float)sqrt(sum2 / n_pix - (double)mean * mean);
				gain = (std > 0.0f) ? TARGET_STD / std : 1.0f;
				printf("[%s] raw mean %.1f  raw std %.2f  ->  gain %.2f\n", tag, mean, std, gain);
			}
			else
			{
				float  hi = HighPercentile(n_pix, c->pFloat, whitePct);
				gain = (hi > 0.0f) ? 255.0f / hi : 1.0f;
				printf("[%s] %.1f percentile = %.2f  ->  gain %.2f\n", tag, whitePct, hi, gain);
			}
		}
		if(mode == MODE_LIC)  QuantizeImage (n_pix, c->pFloat, c->pImage, mean, gain);
		else                  QuantizeSparse(n_pix, c->pFloat, c->pImage, gain);

		snprintf(f_name, sizeof(f_name), "%s_%s_%03d.ppm", c->outPrefix, tag, frame);
		ColorizeImage(n_pix, c->pImage, COLOR_BY_MAGNITUDE ? c->pColor : NULL, c->pRGB, colorGain);
		WriteImage2PPM(n_xres, n_yres, c->pRGB, f_name);
	}
	printf("[%s] wrote %d frames: %s_%s_000.ppm ...\n", tag, NUM_FRAMES, c->outPrefix, tag);
}


///		one vertex of the PLY file (only the fields we need)     ///
typedef struct  {  double x, y, vx, vy;  }  PlyVert;


///		minimal ASCII-only PLY reader: finds x, y, vx, vy among the vertex properties of the vertex element     ///
static int	ReadPLYVertices(const char*  f_name,  int*  pnv,  PlyVert**  pverts)
{
	FILE*	fp = fopen(f_name, "r");
	char	line[1024],  word[64],  name[64];
	int		nverts = 0,  count = 0,  nprop = 0,  nvprop = 0,  inVertex = 0,  col[4] = { -1, -1, -1, -1 };
	PlyVert*	verts = NULL;

	if(fp == NULL)  {  printf("Can't open PLY file %s\n", f_name);  return -1;  }

	while(fgets(line, sizeof(line), fp) != NULL)
	{
		if(strncmp(line, "format", 6) == 0 && strstr(line, "ascii") == NULL)  {  printf("%s: only ASCII PLY is supported by the built-in reader\n", f_name);  fclose(fp);  return -1;  }
		if(sscanf(line, "element %63s %d", word, &count) == 2)
		{
			inVertex = (strcmp(word, "vertex") == 0);
			if(inVertex)  nverts = count;				/// ignore the counts of other elements (e.g. faces)
			if(inVertex)  nprop = 0;
		}
		if(inVertex && sscanf(line, "property %*s %63s", name) == 1)
		{
			if(strcmp(name, "x" ) == 0)  col[0] = nprop;
			if(strcmp(name, "y" ) == 0)  col[1] = nprop;
			if(strcmp(name, "vx") == 0)  col[2] = nprop;
			if(strcmp(name, "vy") == 0)  col[3] = nprop;
			nprop ++;
			nvprop = nprop;
		}
		if(strncmp(line, "end_header", 10) == 0)  break;
	}
	if(nverts < 4 || col[0] < 0 || col[1] < 0 || col[2] < 0 || col[3] < 0)  {  printf("%s: vertex element needs x, y, vx, vy\n", f_name);  fclose(fp);  return -1;  }

	verts = (PlyVert*) malloc( sizeof(PlyVert) * nverts );
	for(int  k = 0;  k < nverts;  k ++)
	{
		double  val[64];
		if(fgets(line, sizeof(line), fp) == NULL)  {  printf("%s: file ends early\n", f_name);  free(verts);  fclose(fp);  return -1;  }
		char*  p = line;
		for(int  c = 0;  c < nvprop && c < 64;  c ++)  {  char*  e;  val[c] = strtod(p, &e);  p = e;  }
		verts[k].x = val[col[0]];  verts[k].y = val[col[1]];  verts[k].vx = val[col[2]];  verts[k].vy = val[col[3]];
	}
	fclose(fp);
	*pnv = nverts;  *pverts = verts;
	return 0;
}

static int	AddUnique(double*  a,  int  n,  double  v,  double  tol)
{
	for(int  k = 0;  k < n;  k ++)  if(fabs(a[k] - v) <= tol)  return n;
	a[n] = v;
	return n + 1;
}

static int	CmpDouble(const void*  p,  const void*  q)
{
	double  d = *(const double*)p - *(const double*)q;
	return (d > 0.0) - (d < 0.0);
}


///		load a PLY file whose vertices form a regular lattice, and store the vectors in a VecLattice     ///
///		(the x, y positions define the grid; vertex order in the file does not matter)                   ///
int		LoadPLYField(const char*  f_name,  VecLattice*  pLat)
{
	int			nv = 0,  nx = 0,  ny = 0;
	PlyVert*	v = NULL;
	double		xmin, xmax, ymin, ymax, tol, dx, dy;

	if(ReadPLYVertices(f_name, &nv, &v) != 0)  return -1;

	xmin = xmax = v[0].x;  ymin = ymax = v[0].y;
	for(int  k = 1;  k < nv;  k ++)
	{
		if(v[k].x < xmin)  xmin = v[k].x;
		if(v[k].x > xmax)  xmax = v[k].x;
		if(v[k].y < ymin)  ymin = v[k].y;
		if(v[k].y > ymax)  ymax = v[k].y;
	}
	tol = 1.0e-6 * fmax(1.0, fmax(xmax - xmin, ymax - ymin));

	double*  xs = (double*) malloc( sizeof(double) * nv );
	double*  ys = (double*) malloc( sizeof(double) * nv );
	for(int  k = 0;  k < nv;  k ++)  {  nx = AddUnique(xs, nx, v[k].x, tol);  ny = AddUnique(ys, ny, v[k].y, tol);  }

	if(nx < 2 || ny < 2 || nx * ny != nv)
	{
		printf("%s: vertices do not form a regular lattice (%d distinct x, %d distinct y, %d vertices)\n", f_name, nx, ny, nv);
		free(v);  free(xs);  free(ys);  return -1;
	}
	qsort(xs, nx, sizeof(double), CmpDouble);
	qsort(ys, ny, sizeof(double), CmpDouble);
	dx = (xs[nx-1] - xs[0]) / (nx - 1);
	dy = (ys[ny-1] - ys[0]) / (ny - 1);
	for(int  k = 1;  k < nx;  k ++)  if(fabs((xs[k] - xs[k-1]) - dx) > 1.0e-4 * dx)  {  printf("%s: lattice spacing in x is not uniform\n", f_name);  free(v);  free(xs);  free(ys);  return -1;  }
	for(int  k = 1;  k < ny;  k ++)  if(fabs((ys[k] - ys[k-1]) - dy) > 1.0e-4 * dy)  {  printf("%s: lattice spacing in y is not uniform\n", f_name);  free(v);  free(xs);  free(ys);  return -1;  }

	pLat->nx = nx;  pLat->ny = ny;
	pLat->x0 = xs[0];  pLat->x1 = xs[nx-1];
	pLat->y0 = ys[0];  pLat->y1 = ys[ny-1];
	pLat->vx = (double*) calloc(nv, sizeof(double));
	pLat->vy = (double*) calloc(nv, sizeof(double));

	char*  filled = (char*) calloc(nv, 1);
	for(int  k = 0;  k < nv;  k ++)
	{
		int  ix = (int) floor((v[k].x - xs[0]) / dx + 0.5);
		int  iy = (int) floor((v[k].y - ys[0]) / dy + 0.5);
		if(ix < 0 || ix >= nx || iy < 0 || iy >= ny || filled[iy * nx + ix])
		{
			printf("%s: duplicate or misplaced lattice vertex\n", f_name);
			free(v);  free(xs);  free(ys);  free(filled);  free(pLat->vx);  free(pLat->vy);  return -1;
		}
		filled[iy * nx + ix] = 1;
		pLat->vx[iy * nx + ix] = v[k].vx;
		pLat->vy[iy * nx + ix] = v[k].vy;
	}
	free(v);  free(xs);  free(ys);  free(filled);
	return 0;
}


///		bilinearly resample the lattice onto the image pixel grid (pVectr holds image-space vectors)     ///
///		world y points up but image rows count downward, so row 0 is y1 and the y component is negated    ///
void	ResampleLattice(const VecLattice*  pLat,  int  n_xres,  int  n_yres,  float*  pVectr)
{
	double  dx = (pLat->x1 - pLat->x0) / (pLat->nx - 1);
	double  dy = (pLat->y1 - pLat->y0) / (pLat->ny - 1);

	for(int  j = 0;  j < n_yres;  j ++)
		for(int  i = 0;  i < n_xres;  i ++)
		{
			double  wx = pLat->x0 + (i + 0.5) / n_xres * (pLat->x1 - pLat->x0);		/// world position of the pixel centre
			double  wy = pLat->y1 - (j + 0.5) / n_yres * (pLat->y1 - pLat->y0);
			double  u  = (wx - pLat->x0) / dx;
			double  w  = (wy - pLat->y0) / dy;
			int     iu = (int) u;   if(iu > pLat->nx - 2)  iu = pLat->nx - 2;
			int     iw = (int) w;   if(iw > pLat->ny - 2)  iw = pLat->ny - 2;
			double  fu = u - iu,  fw = w - iw;
			int     k00 = iw * pLat->nx + iu,  k10 = k00 + 1,  k01 = k00 + pLat->nx,  k11 = k01 + 1;
			double  vx = (1-fu)*(1-fw)*pLat->vx[k00] + fu*(1-fw)*pLat->vx[k10] + (1-fu)*fw*pLat->vx[k01] + fu*fw*pLat->vx[k11];
			double  vy = (1-fu)*(1-fw)*pLat->vy[k00] + fu*(1-fw)*pLat->vy[k10] + (1-fu)*fw*pLat->vy[k01] + fu*fw*pLat->vy[k11];
			int     index = (j * n_xres + i) << 1;
			pVectr[index    ] = (float)  vx;
			pVectr[index + 1] = (float) -vy;
		}
}


///		normalize the vector field     ///
void    NormalizVectrs(int  n_xres,  int  n_yres,  float*  pVectr)
{
	for(int	 j = 0;  j < n_yres;  j ++)
		for(int	 i = 0;  i < n_xres;  i ++)
		{
			int		index = (j * n_xres + i) << 1;
			float	vcMag = (float)(  sqrt( (double)(pVectr[index] * pVectr[index] + pVectr[index + 1] * pVectr[index + 1]) )  );
			float	scale = (vcMag == 0.0f) ? 0.0f : 1.0f / vcMag;
			pVectr[index    ] *= scale;
			pVectr[index + 1] *= scale;
		}
}


///		make white noise as the LIC input texture; NOISE_CELL x NOISE_CELL pixel grains     ///
void	MakeWhiteNoise(int  n_xres,  int  n_yres,  unsigned char*  pNoise)
{
	int  cw = (n_xres + NOISE_CELL - 1) / NOISE_CELL;
	int  ch = (n_yres + NOISE_CELL - 1) / NOISE_CELL;
	unsigned char*  cell = (unsigned char*) malloc(cw * ch);

	for(int  k = 0;  k < cw * ch;  k ++)
	{
		int  r = rand();
		r = (  (r & 0xff) + ( (r & 0xff00) >> 8 )  ) & 0xff;
		cell[k] = (unsigned char) r;
	}
	for(int  j = 0;  j < n_yres;  j ++)
		for(int  i = 0;  i < n_xres;  i ++)
			pNoise[j * n_xres + i] = cell[(j / NOISE_CELL) * cw + (i / NOISE_CELL)];

	free(cell);
}


///		generate box filter LUTs (cumulative weight grows linearly with arc length)     ///
void    GenBoxFiltrLUT(int  LUTsiz,  float*  p_LUT0,  float*  p_LUT1)
{
	for(int  i = 0;  i < LUTsiz;  i ++)  p_LUT0[i] = p_LUT1[i] = (float)i;
}


///		periodic filter kernel k(s) = Hanning window * (1 + cos(omega*s + phase)) / 2, s = signed arc length     ///
static float	RippleKernel(float  s,  float  krnlen,  float  omega,  float  phase,  float  depth)
{
	float  window = 0.5f * (1.0f + cosf(PI_F * s / krnlen));
	float  ripple = 0.5f * (1.0f + cosf(omega * s + phase));
	if(depth < 1.0f)  ripple = 1.0f - depth * (1.0f - ripple);		/// depth 1 = full ripple (0..1), depth 0 = no ripple at all
	return window * ripple;
}


///		generate the cumulative-weight LUTs for the phase-shifted ripple kernel     ///
///		LUT[i] = integral of the kernel from 0 to s_i = i * krnlen / (LUTsiz-1)     ///
///		p_LUT0 : forward  half, k(+s)  (phase  +phi)                               ///
///		p_LUT1 : backward half, k(-s)  (phase  -phi, since cos is even)            ///
void    GenRippleFiltrLUT(int  LUTsiz,  float*  p_LUT0,  float*  p_LUT1,  float  krnlen,  float  wavelen,  float  phase,  float  depth)
{
	float  ds    = krnlen / (LUTsiz - 1);
	float  omega = 2.0f * PI_F / wavelen;

	p_LUT0[0] = p_LUT1[0] = 0.0f;
	for(int  i = 1;  i < LUTsiz;  i ++)
	{
		float  s0 = (i - 1) * ds;
		float  s1 =  i      * ds;
		p_LUT0[i] = p_LUT0[i-1] + 0.5f * ds * ( RippleKernel(s0, krnlen, omega,  phase, depth) + RippleKernel(s1, krnlen, omega,  phase, depth) );
		p_LUT1[i] = p_LUT1[i-1] + 0.5f * ds * ( RippleKernel(s0, krnlen, omega, -phase, depth) + RippleKernel(s1, krnlen, omega, -phase, depth) );
	}
}


///		map raw LIC values to [0,255] with a fixed gain about the frame-0 mean     ///
void	QuantizeImage(int  n_pix,  float*  pFloat,  unsigned char*  pImage,  float  mean,  float  gain)
{
	for(int  k = 0;  k < n_pix;  k ++)
	{
		float  v = 127.5f + gain * (pFloat[k] - mean);
		v = (v <   0.0f) ?   0.0f : v;
		v = (v > 255.0f) ? 255.0f : v;
		pImage[k] = (unsigned char) v;
	}
}


///		per-pixel magnitude of the (not yet normalized) image-space vector field     ///
void	ComputeMagnitudes(int  n_pix,  float*  pVectr,  float*  pMag)
{
	for(int  k = 0;  k < n_pix;  k ++)
		pMag[k] = (float) sqrt( (double)(pVectr[2*k] * pVectr[2*k] + pVectr[2*k+1] * pVectr[2*k+1]) );
}


///		"jet"-style color ramp: blue, then cyan, green, yellow, and at t = 1 dark red. The ramp is entered at COLOR_RAMP_START,     ///
///		so the lowest magnitudes get a bright blue instead of the very dark blue the full jet ramp starts with.                    ///
static float	RampChannel(float  t,  float  centre)
{
	float  v = 1.5f - fabsf(4.0f * t - centre);
	return (v < 0.0f) ? 0.0f : ( (v > 1.0f) ? 1.0f : v );
}

static int	CmpFloat(const void*  p,  const void*  q)
{
	float  d = *(const float*)p - *(const float*)q;
	return (d > 0.0f) - (d < 0.0f);
}

///		map each pixel's magnitude to a base color. The color range is the range of magnitudes actually present in     ///
///		this file, with the lowest and highest COLOR_CLIP_PERCENT % ignored so that a few extreme vectors cannot        ///
///		squeeze everything else into one color.                                                                           ///
void	MakeMagnitudeColors(int  n_pix,  float*  pMag,  unsigned char*  pColor)
{
	float*  sorted = (float*) malloc( sizeof(float) * n_pix );
	memcpy(sorted, pMag, sizeof(float) * n_pix);
	qsort(sorted, n_pix, sizeof(float), CmpFloat);

	int    clip = (int)( n_pix * COLOR_CLIP_PERCENT / 100.0f );
	float  mn = sorted[clip],  mx = sorted[n_pix - 1 - clip];
	float  range = (mx > mn) ? (mx - mn) : 1.0f;
	printf("color range: magnitude %g (blue) ... %g (red)   [file min %g, max %g]\n", mn, mx, sorted[0], sorted[n_pix - 1]);
	free(sorted);

	for(int  k = 0;  k < n_pix;  k ++)
	{
		float  t = (pMag[k] - mn) / range;
		t = (t < 0.0f) ? 0.0f : ( (t > 1.0f) ? 1.0f : t );		/// magnitudes outside the clipped range take the end colors
		t = COLOR_RAMP_START + (1.0f - COLOR_RAMP_START) * t;		/// skip the darkest part of the ramp
		pColor[3*k    ] = (unsigned char)( 255.0f * RampChannel(t, 3.0f) + 0.5f );		/// red
		pColor[3*k + 1] = (unsigned char)( 255.0f * RampChannel(t, 2.0f) + 0.5f );		/// green
		pColor[3*k + 2] = (unsigned char)( 255.0f * RampChannel(t, 1.0f) + 0.5f );		/// blue
	}
}


///		combine the gray LIC image with the base colors (pColor == NULL gives plain gray)     ///
void	ColorizeImage(int  n_pix,  unsigned char*  pImage,  unsigned char*  pColor,  unsigned char*  pRGB,  float  colorGain)
{
	for(int  k = 0;  k < n_pix;  k ++)
	{
		if(pColor == NULL)
		{
			pRGB[3*k] = pRGB[3*k + 1] = pRGB[3*k + 2] = pImage[k];
			continue;
		}
		float  f = colorGain * pImage[k] / 255.0f;
		f = (f > 1.0f) ? 1.0f : f;
		for(int  c = 0;  c < 3;  c ++)  pRGB[3*k + c] = (unsigned char)( pColor[3*k + c] * f + 0.5f );
	}
}


///		write an RGB image (3 bytes per pixel) to a binary PPM file     ///
void	WriteImage2PPM(int  n_xres,  int  n_yres,  unsigned char*  pRGB,  char*  f_name)
{
	FILE*	o_file;
	if(   ( o_file = fopen(f_name, "wb") )  ==  NULL   )
	{
		printf("Can't open output file %s\n", f_name);
		return;
	}

	fprintf(o_file, "P6\n%d %d\n255\n", n_xres, n_yres);
	fwrite(pRGB, 1, (size_t) n_xres * n_yres * 3, o_file);

	fclose (o_file);	o_file = NULL;
}


///		sparse noise: a fraction `density` of the pixels are dot centers; each dot is a single bright pixel, or (sigma > 0) a     ///
///		soft round blob. Everything else is black. The random-number sequence does not depend on the dot size.                               ///
void	MakeSparseNoise(int  n_xres,  int  n_yres,  unsigned char*  pNoise,  float  density,  float  sigma)
{
	int  R = (sigma > 0.0f) ? (int) ceilf(2.5f * sigma) : 0;

	memset(pNoise, 0, (size_t) n_xres * n_yres);
	for(int  j = 0;  j < n_yres;  j ++)
		for(int  i = 0;  i < n_xres;  i ++)
			if( rand() < density * ((double)RAND_MAX + 1.0) )
				for(int  dj = -R;  dj <= R;  dj ++)
					for(int  di = -R;  di <= R;  di ++)
					{
						int  x = i + di,  y = j + dj;
						if(x < 0 || x >= n_xres || y < 0 || y >= n_yres)  continue;
						float  v = (R == 0) ? 255.0f : 255.0f * expf( -(float)(di * di + dj * dj) / (2.0f * sigma * sigma) );
						if(v > pNoise[y * n_xres + x])  pNoise[y * n_xres + x] = (unsigned char)(v + 0.5f);
					}
}


///		value below which `percent` % of the data lies     ///
float	HighPercentile(int  n,  float*  pData,  float  percent)
{
	float*  sorted = (float*) malloc( sizeof(float) * n );
	memcpy(sorted, pData, sizeof(float) * n);
	qsort(sorted, n, sizeof(float), CmpFloat);
	int    k = (int)( n * percent / 100.0f );
	float  v = sorted[(k < n) ? k : n - 1];
	free(sorted);
	return v;
}


///		sparse-noise images keep a black background: plain gain, no offset     ///
void	QuantizeSparse(int  n_pix,  float*  pFloat,  unsigned char*  pImage,  float  gain)
{
	for(int  k = 0;  k < n_pix;  k ++)
	{
		float  v = gain * pFloat[k];
		pImage[k] = (unsigned char)( (v < 0.0f) ? 0.0f : ( (v > 255.0f) ? 255.0f : v ) );
	}
}


///		OLIC ramp kernel: one-sided, so a dot only lights up the streamline that leads INTO it (a "comet" with its head     ///
///		at the dot and its tail trailing upstream). The ramp falls from 1 to 0 over `period`; shifting the ramp along s   ///
///		by phaseFrac * period moves the comet heads downstream. A half-Hanning window fades the far end smoothly.          ///
///		Only the forward LUT is filled; the backward LUT stays zero, which FlowImagingLIC takes as "don't trace backward". ///
static float	RampKernel(float  s,  float  krnlen,  float  period,  float  shift)
{
	float  window = 0.5f * (1.0f + cosf(PI_F * s / krnlen));
	if(OLIC_WINDOW_FADE > 0.0f)
	{	/// flat-topped window: comets are full strength over most of the kernel and fade in / out only at the ends
		float  fin  = (s < OLIC_WINDOW_FADE)           ? 0.5f * (1.0f - cosf(PI_F * s / OLIC_WINDOW_FADE))             : 1.0f;
		float  fout = (krnlen - s < OLIC_WINDOW_FADE)  ? 0.5f * (1.0f - cosf(PI_F * (krnlen - s) / OLIC_WINDOW_FADE))  : 1.0f;
		window = fin * fout;
	}
	float  u      = fmodf(s + shift, period);					/// distance into the current ramp period, 0 .. period
	if(u >= OLIC_COMET_LENGTH)  return 0.0f;					/// the gap between two comets
	u /= OLIC_COMET_LENGTH;										/// 0 (bright head) .. 1 (end of the tail)
	return window * ( (OLIC_RAMP_POWER == 1.0f) ? (1.0f - u) : powf(1.0f - u, OLIC_RAMP_POWER) );
}

void    GenRampFiltrLUT(int  LUTsiz,  float*  p_LUT0,  float*  p_LUT1,  float  krnlen,  float  period,  float  phaseFrac)
{
	float  ds    = krnlen / (LUTsiz - 1);
	float  shift = phaseFrac * period;

	p_LUT0[0] = p_LUT1[0] = 0.0f;
	for(int  i = 1;  i < LUTsiz;  i ++)
	{
		p_LUT0[i] = p_LUT0[i-1] + 0.5f * ds * ( RampKernel((i - 1) * ds, krnlen, period, shift) + RampKernel(i * ds, krnlen, period, shift) );
		p_LUT1[i] = 0.0f;
	}
}


///		flow imaging (visualization) through Line Integral Convolution     ///
///		(unchanged from MiniLIC.c except for the final contrast gain)       ///
void	FlowImagingLIC(int     n_xres,  int     n_yres,  float*  pVectr,  unsigned char*  pNoise,  float*  pFloat,
		float*  p_LUT0,  float*  p_LUT1,  float   krnlen,  float   normW)
{
	int		vec_id;
	int		advDir;
	int		advcts;
	int		ADVCTS = (int) krnlen * 3;
	float	vctr_x;
	float	vctr_y;
	float	clp0_x;
	float	clp0_y;
	float	clp1_x;
	float	clp1_y;
	float	samp_x;
	float	samp_y;
	float	tmpLen;
	float	segLen;
	float	curLen;
	float	prvLen;
	float	W_ACUM;
	float	texVal;
	float	smpWgt;
	float	t_acum[2];
	float	w_acum[2];
	float*	wgtLUT = NULL;
	float	len2ID = (DISCRETE_FILTER_SIZE - 1) / krnlen;

	for(int  j = 0;	 j < n_yres;  j ++)
		for(int  i = 0;	 i < n_xres;  i ++)
		{
			t_acum[0] = t_acum[1] = w_acum[0] = w_acum[1] = 0.0f;

			for(advDir = 0;  advDir < 2;  advDir ++)
			{
				if(advDir == 1 && p_LUT1[DISCRETE_FILTER_SIZE - 1] <= 0.0f)  continue;		/// one-sided kernel (OLIC): nothing to trace backward

				advcts = 0;
				curLen = 0.0f;
				clp0_x = i + 0.5f;
				clp0_y = j + 0.5f;

				wgtLUT = (advDir == 0) ? p_LUT0 : p_LUT1;

				while( curLen < krnlen && advcts < ADVCTS )
				{
					vec_id = ( (int)(clp0_y) * n_xres + (int)(clp0_x) ) << 1;
					vctr_x = pVectr[vec_id    ];
					vctr_y = pVectr[vec_id + 1];

					if( vctr_x == 0.0f && vctr_y == 0.0f )
					{
						t_acum[advDir] = (advcts == 0) ? 0.0f : t_acum[advDir];
						w_acum[advDir] = (advcts == 0) ? 1.0f : w_acum[advDir];
						break;
					}

					vctr_x = (advDir == 0) ? vctr_x : -vctr_x;
					vctr_y = (advDir == 0) ? vctr_y : -vctr_y;

					segLen = LINE_SQUARE_CLIP_MAX;
					segLen = (vctr_x < -VECTOR_COMPONENT_MIN) ? ( (int)(     clp0_x         ) - clp0_x ) / vctr_x : segLen;
					segLen = (vctr_x >  VECTOR_COMPONENT_MIN) ? ( (int)( (int)(clp0_x) + 1.5f ) - clp0_x ) / vctr_x : segLen;
					segLen = (vctr_y < -VECTOR_COMPONENT_MIN) ?
						(      (    (  tmpLen = ( (int)(     clp0_y)          - clp0_y ) / vctr_y  )  <  segLen    ) ? tmpLen : segLen      )
						: segLen;
					segLen = (vctr_y >  VECTOR_COMPONENT_MIN) ?
						(      (    (  tmpLen = ( (int)( (int)(clp0_y) + 1.5f ) - clp0_y ) / vctr_y  )  <  segLen    ) ? tmpLen : segLen      )
						: segLen;

					prvLen = curLen;
					curLen+= segLen;
					segLen+= 0.0004f;

					segLen = (curLen > krnlen) ? ( (curLen = krnlen) - prvLen ) : segLen;

					clp1_x = clp0_x + vctr_x * segLen;
					clp1_y = clp0_y + vctr_y * segLen;

					samp_x = (clp0_x + clp1_x) * 0.5f;
					samp_y = (clp0_y + clp1_y) * 0.5f;

					///a nearly axis-parallel vector is not clipped along its small component, so the sample can drift a hair outside the
					///image (e.g. y = 400.0001); clamp the pixel indices so the read never leaves the noise buffer
					{
						int  smp_i = (int)(samp_x),  smp_j = (int)(samp_y);
						smp_i = (smp_i < 0) ? 0 : ( (smp_i >= n_xres) ? n_xres - 1 : smp_i );
						smp_j = (smp_j < 0) ? 0 : ( (smp_j >= n_yres) ? n_yres - 1 : smp_j );
						texVal = pNoise[ smp_j * n_xres + smp_i ];
					}

					W_ACUM = wgtLUT[ (int)(curLen * len2ID) ];
					smpWgt = W_ACUM - w_acum[advDir];
					w_acum[advDir]  = W_ACUM;
					t_acum[advDir] += texVal * smpWgt;

					advcts ++;
					clp0_x = clp1_x;
					clp0_y = clp1_y;

					if( clp0_x < 0.0f || clp0_x >= n_xres || clp0_y < 0.0f || clp0_y >= n_yres)  break;
				}
			}

			///normalize the accumulated composite texture///
			texVal = (normW > 0.0f) ? (t_acum[0] + t_acum[1]) / normW : (t_acum[0] + t_acum[1]) / (w_acum[0] + w_acum[1]);

			///store the raw (unscaled) result; contrast mapping is done once for the whole animation///
			pFloat[j * n_xres + i] = texVal;
		}
}
