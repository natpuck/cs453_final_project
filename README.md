# CS453 Final Project: OLIC and animation
Final Project for CS 453 - Scientific Visualization (Team 9)

## How to Run
1. The file to compile is **base_LIC\LICanim.c**
2. Create a folder within **base_LIC** called **out**
3. If working within VSCode on Windows:
    1. In the directory tab on the left, click the **LICanim.c** file. 
    2. Go to **Run and Debug** and choose **C/C++: cl.exe build and debug active file**. This should create a launch.json and task.json file.
    3. Set up launch.json with an argument line having the path to the vector file of your choice (must be a PLY file type!)
        - PLY vector files are included under **base_LIC\data**
    4. Press **F5** or click the **Run** tab and select **Start Debugging**

### Values you can play around with
- **SQUARE_FLOW_FIELD_SZ**: The image width in pixels. Set to 400 by default.
- **RIPPLE_WAVELENGTH**: The wavelength of the cosine ripple along a streamline (in pixels). Set to 12.0f by default.
- **SPARSE_RIPPLE_WAVELENGTH**: The ripple wavelength for sparse-noise LIC. Set to 12.0f by default.
- **SPARSE_KERNEL_LENGTH**: Half-length of the (symmetric, rippled) kernel used for sparse-noise LIC. 20.0f by default.
- **OLIC_KERNEL_LENGTH**: Length of the one-sided OLIC ramp (the "comet" length). 18.0f by default.

## Output
Frames of animation for LIC, sparse noise LIC, and OLIC will be created and stored in the **out** folder. These files are ppm files,
which might require a program like Gimp to be able to view.

## How to Create a GIF
If you have ffmpeg installed:
1. Open **base_LIC** in a terminal
2. Enter `ffmpeg -framerate 24 -stream_loop 7 -i out/v`[vector ply file number]`_`[lic/olic/sparse]`_%03d.ppm -pix_fmt rgb8` [lic/olic/sparse]`.gif`
    - Example for v8.ply OLIC: `ffmpeg -framerate 24 -stream_loop 7 -i out/v8_olic_%03d.ppm -pix_fmt rgb8 olic.gif`
