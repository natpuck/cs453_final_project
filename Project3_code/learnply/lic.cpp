////////////////////////////////////////////////////////////////////////////
///		     Line Integral Convolution for Flow Visualization			///
///							 Initial  Version							///
///							   May 15, 1999								///
///									by									///
///                             Zhanping Liu								///
///                      (zhanping@erc.msstate.edu)                      ///
///								while with								///
///						   Graphics  Laboratory							///
///						    Peking  University							///
///							   P. R.  China							    ///
///----------------------------------------------------------------------///
///							 Later  Condensed							///
///                             May 4,  2002								///
///          VAIL (Visualization Analysis & Imaging Laboratory)          ///
///                  ERC  (Engineering Research Center)                  ///
///                     Mississippi State University                     ///
////////////////////////////////////////////////////////////////////////////


////////////////////////////////////////////////////////////////////////////
///This code was developed  based on  the original algorithm  proposed by///
///Brian Cabral  and  Leith (Casey) Leedom  in the paper  "Imaging Vector///
///Fields Using Line Integral Convolution", published  in  Proceedings of///
///ACM  SigGraph 93,  Aug 2-6,  Anaheim,  California,  pp. 263-270, 1993.///
///Permission to use, copy, modify, distribute and sell this code for any///
///purpose is hereby granted without fee,  provided that the above notice///
///appears in all copies  and  that both that notice and  this permission///
///appear in supporting documentation. The  developer  of this code makes///
///no  representations  about  the  suitability  of  this  code  for  any///
///purpose.  It is provided "as is"  without express or implied warranty.///
////////////////////////////////////////////////////////////////////////////

// Image Based Flow Visualization (Van Wijk 2002)
//https://www.win.tue.nl/~vanwijk/ibfv/

/*
 * The following is the combination of Zhanping's LIC code and
 * our class's implementation of Wan Vijk's IBFV.
*/

#include <stdio.h>
#include <iostream>
#include <string.h>
#include "lic.h"

LIC::LIC(Polyhedron* p, int w, int h)
{

	poly = p;

	n_xres = w;
	n_yres = h;

	pixels = (unsigned char*)malloc(sizeof(unsigned char) * n_xres * n_yres * 3);
	memset(pixels, 255, sizeof(unsigned char) * n_xres * n_yres * 3);

	tmax = n_xres / (scale * npn);
	dmax = scale / n_xres;

	// creation of noise:

	int lut[256];
	int phase[npn][npn];
	GLubyte pat[npn][npn][4];
	int i, j, k;
	
	// first line of lut filled with simple block pulse
	for (i = 0; i < 256; i++) lut[i] = i < 127 ? 0 : 255;
	// for each pixel of pattern, a random phase is generated
	// and stored in phase[][]
	for (i = 0; i < npn; i++)
		for (j = 0; j < npn; j++) phase[i][j] = rand() % 256;

	// 256 patterns
	for (i = 0; i < npn; i++) {
		for (j = 0; j < npn; j++) {
			pat[i][j][0] =
				pat[i][j][1] =
				pat[i][j][2] = lut[(phase[i][j]) % 255];
			pat[i][j][3] = alpha;
		}
	}
	glNewList(1, GL_COMPILE);
	glTexImage2D(GL_TEXTURE_2D, 0, 4, npn, npn, 0,
				 GL_RGBA, GL_UNSIGNED_BYTE, pat);
	glEndList();
}

LIC::~LIC()
{
	poly = NULL;

	free(pVectr);
	free(p_LUT0);
	free(p_LUT1);
	free(pNoise);
	free(pImage);
	free(pixels);
}

// lightly modified function from source code;
// ---> keeping this here in case we need it later
void LIC::flowImagingLIC()
{
	if (!pVectr) {
		std::cout << "pVectr isn't initialized.";
		return;
	}
	int krnlen = LOWPASS_FILTR_LENGTH;
	int		vec_id;						///ID in the VECtor buffer (for the input flow field)
	int		advDir;						///ADVection DIRection (0: positive;  1: negative)
	int		advcts;						///number of ADVeCTion stepS per direction (a step counter)
	int		ADVCTS = (int)krnlen * 3;	///MAXIMUM number of advection steps per direction to break dead loops
	float	vctr_x;						///x-component  of the VeCToR at the forefront point
	float	vctr_y;						///y-component  of the VeCToR at the forefront point
	float	clp0_x;						///x-coordinate of CLiP point 0 (current)
	float	clp0_y;						///y-coordinate of CLiP point 0	(current)
	float	clp1_x;						///x-coordinate of CLiP point 1 (next   )
	float	clp1_y;						///y-coordinate of CLiP point 1 (next   )
	float	samp_x;						///x-coordinate of the SAMPle in the current pixel
	float	samp_y;						///y-coordinate of the SAMPle in the current pixel
	float	tmpLen;						///TeMPorary LENgth of a trial clipped-segment
	float	segLen;						///SEGment   LENgth
	float	curLen;						///CURrent   LENgth of the streamline
	float	prvLen;						///PReVious  LENgth of the streamline		
	float	W_ACUM;						///ACcuMulated Weight from the seed to the current streamline forefront
	float	texVal;						///TEXture VALue
	float	smpWgt;						///WeiGhT of the current SaMPle
	float	t_acum[2];					///two ACcUMulated composite Textures for the two directions, perspectively
	float	w_acum[2];					///two ACcUMulated Weighting values   for the two directions, perspectively
	float* wgtLUT = nullptr;				///WeiGhT Look Up Table pointing to the target filter LUT
	float	len2ID = (DISCRETE_FILTER_SIZE - 1) / krnlen;	///map a curve LENgth TO an ID in the LUT

	///for each pixel in the 2D output LIC image///
	for (int j = 0; j < n_yres; j++)
		for (int i = 0; i < n_xres; i++)
		{
			///init the composite texture accumulators and the weight accumulators///
			t_acum[0] = t_acum[1] = w_acum[0] = w_acum[1] = 0.0f;

			///for either advection direction///
			for (advDir = 0; advDir < 2; advDir++)
			{
				///init the step counter, curve-length measurer, and streamline seed///
				advcts = 0;
				curLen = 0.0f;
				clp0_x = i + 0.5f;
				clp0_y = j + 0.5f;

				///access the target filter LUT///
				wgtLUT = (advDir == 0) ? p_LUT0 : p_LUT1;

				///until the streamline is advected long enough or a tightly  spiralling center / focus is encountered///
				while (curLen < krnlen && advcts < ADVCTS)
				{
					///access the vector at the sample///
					vec_id = ((int)(clp0_y)*n_xres + (int)(clp0_x)) << 1;
					vctr_x = pVectr[vec_id];
					vctr_y = pVectr[vec_id + 1];

					///in case of a critical point///
					if (vctr_x == 0.0f && vctr_y == 0.0f)
					{
						t_acum[advDir] = (advcts == 0) ? 0.0f : t_acum[advDir];		   ///this line is indeed unnecessary
						w_acum[advDir] = (advcts == 0) ? 1.0f : w_acum[advDir];
						break;
					}

					///negate the vector for the backward-advection case///
					vctr_x = (advDir == 0) ? vctr_x : -vctr_x;
					vctr_y = (advDir == 0) ? vctr_y : -vctr_y;

					///clip the segment against the pixel boundaries --- find the shorter from the two clipped segments///
					///replace  all  if-statements  whenever  possible  as  they  might  affect the computational speed///
					segLen = LINE_SQUARE_CLIP_MAX;
					segLen = (vctr_x < -VECTOR_COMPONENT_MIN) ? ((int)(clp0_x)-clp0_x) / vctr_x : segLen;
					segLen = (vctr_x > VECTOR_COMPONENT_MIN) ? ((int)((int)(clp0_x)+1.5f) - clp0_x) / vctr_x : segLen;
					segLen = (vctr_y < -VECTOR_COMPONENT_MIN) ?
						(((tmpLen = ((int)(clp0_y)-clp0_y) / vctr_y) < segLen) ? tmpLen : segLen)
						: segLen;
					segLen = (vctr_y > VECTOR_COMPONENT_MIN) ?
						(((tmpLen = ((int)((int)(clp0_y)+1.5f) - clp0_y) / vctr_y) < segLen) ? tmpLen : segLen)
						: segLen;

					///update the curve-length measurers///
					prvLen = curLen;
					curLen += segLen;
					segLen += 0.0004f;

					///check if the filter has reached either end///
					segLen = (curLen > krnlen) ? ((curLen = krnlen) - prvLen) : segLen;

					///obtain the next clip point///
					clp1_x = clp0_x + vctr_x * segLen;
					clp1_y = clp0_y + vctr_y * segLen;

					///obtain the middle point of the segment as the texture-contributing sample///
					samp_x = (clp0_x + clp1_x) * 0.5f;
					samp_y = (clp0_y + clp1_y) * 0.5f;

					///obtain the texture value of the sample///
					texVal = pNoise[(int)(samp_y)*n_xres + (int)(samp_x)];

					///update the accumulated weight and the accumulated composite texture (texture x weight)///
					W_ACUM = wgtLUT[(int)(curLen * len2ID)];
					smpWgt = W_ACUM - w_acum[advDir];
					w_acum[advDir] = W_ACUM;
					t_acum[advDir] += texVal * smpWgt;

					///update the step counter and the "current" clip point///
					advcts++;
					clp0_x = clp1_x;
					clp0_y = clp1_y;

					///check if the streamline has gone beyond the flow field///
					if (clp0_x < 0.0f || clp0_x >= n_xres || clp0_y < 0.0f || clp0_y >= n_yres)  break;
				}
			}

			///normalize the accumulated composite texture///
			texVal = (t_acum[0] + t_acum[1]) / (w_acum[0] + w_acum[1]);

			///clamp the texture value against the displayable intensity range [0, 255]
			texVal = (texVal < 0.0f) ? 0.0f : texVal;
			texVal = (texVal > 255.0f) ? 255.0f : texVal;
			pImage[j * n_xres + i] = (unsigned char)texVal;
		}
}

// testing out drawIBFV() code in here
void LIC::drawLIC()
{
	glEnable(GL_POLYGON_OFFSET_FILL);
	glPolygonOffset(1., 2.);

	glEnable(GL_DEPTH_TEST);
	glPolygonMode(GL_FRONT_AND_BACK, GL_FILL);
	glShadeModel(GL_SMOOTH);

	glDisable(GL_LIGHTING);
	glDisable(GL_LIGHT0);
	glDisable(GL_LIGHT1);
	glDisable(GL_BLEND);

	glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_REPEAT);
	glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_REPEAT);
	glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
	glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
	glTexEnvf(GL_TEXTURE_ENV, GL_TEXTURE_ENV_MODE, GL_REPLACE);

	glEnable(GL_TEXTURE_2D);
	glShadeModel(GL_FLAT);
	glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);

	glClearColor(0.5, 0.5, 0.5, 1.0);  // background for rendering color coding and lighting
	glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);

	// draw the mesh using pixels and use vector field to advect texture coordinates
	glTexImage2D(GL_TEXTURE_2D, 0, GL_RGB, n_xres, n_yres, 0,
				 GL_RGB, GL_UNSIGNED_BYTE, pixels);

	double modelview_matrix[16], projection_matrix[16];
	int viewport[4];
	glGetDoublev(GL_MODELVIEW_MATRIX, modelview_matrix);
	glGetDoublev(GL_PROJECTION_MATRIX, projection_matrix);
	glGetIntegerv(GL_VIEWPORT, viewport);


	// This section does the IBFV, so I've commented it out

	//for (int i = 0; i < poly->nquads; i++)
	//{
	//	Quad* qtemp = poly->qlist[i];

	//	glBegin(GL_QUADS);
	//	for (int j = 0; j < 4; j++)
	//	{
	//		Vertex* vtemp = qtemp->verts[j];

	//		double tx, ty, dummy;
	//		gluProject((GLdouble)vtemp->x, (GLdouble)vtemp->y, (GLdouble)vtemp->z,
	//			modelview_matrix, projection_matrix, viewport, &tx, &ty, &dummy);


	//		float px;
	//		float py;

	//		tx = tx / n_xres;
	//		ty = ty / n_yres;

	//		icVector2 dp = icVector2(vtemp->vx, vtemp->vy);
	//		normalize(dp);
	//		dp *= dmax;

	//		double dx = -dp.x;
	//		double dy = -dp.y;

	//		px = tx + dx;
	//		py = ty + dy;


	//		glTexCoord2f(px, py);
	//		glVertex3d(vtemp->x, vtemp->y, vtemp->z);
	//	}
	//	glEnd();
	//}

	glEnable(GL_BLEND);

	// blend in noise pattern
	glMatrixMode(GL_PROJECTION);
	glPushMatrix();
	glLoadIdentity();

	glMatrixMode(GL_MODELVIEW);
	glPushMatrix();
	glLoadIdentity();

	glTranslatef(-1.0, -1.0, 0.0);
	glScalef(2.0, 2.0, 1.0);

	glCallList(1);

	glBegin(GL_QUAD_STRIP);

	glTexCoord2f(0.0, 0.0);  glVertex2f(0.0, 0.0);
	glTexCoord2f(0.0, tmax); glVertex2f(0.0, 1.0);
	glTexCoord2f(tmax, 0.0);  glVertex2f(1.0, 0.0);
	glTexCoord2f(tmax, tmax); glVertex2f(1.0, 1.0);
	glEnd();
	glDisable(GL_BLEND);

	glMatrixMode(GL_MODELVIEW);
	glPopMatrix();

	glMatrixMode(GL_PROJECTION);
	glPopMatrix();

	glReadPixels(0, 0, n_xres, n_yres, GL_RGB, GL_UNSIGNED_BYTE, pixels);

	//
	// draw the mesh using pixels without advecting texture coords
	glClearColor(1.0, 1.0, 1.0, 1.0);  // background for rendering color coding and lighting
	glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
	glTexImage2D(GL_TEXTURE_2D, 0, GL_RGB, n_xres, n_yres, 0, GL_RGB, GL_UNSIGNED_BYTE, pixels);
	for (int i = 0; i < poly->nquads; i++)
	{
		Quad* qtemp = poly->qlist[i];
		glBegin(GL_QUADS);
		for (int j = 0; j < 4; j++)
		{
			Vertex* vtemp = qtemp->verts[j];
			double tx, ty, dummy;
			gluProject((GLdouble)vtemp->x, (GLdouble)vtemp->y, (GLdouble)vtemp->z,
				modelview_matrix, projection_matrix, viewport, &tx, &ty, &dummy);
			tx = tx / n_xres;
			ty = ty / n_yres;
			glTexCoord2f(tx, ty);
			glVertex3d(vtemp->x, vtemp->y, vtemp->z);
		}
		glEnd();
	}
	glDisable(GL_TEXTURE_2D);
	glDisable(GL_BLEND);
	glShadeModel(GL_SMOOTH);

}