# Geometric Image Processor

A high-performance C++17 library for geometric image processing. While the core geometric algorithms are implemented from scratch (no external libraries used for logic), this version uses **OpenCV** for enhanced image visualization and display.

## Features

- **Points & Vectors**: Distance, dot product, cross product, and midpoints.
- **Lines & Segments**: Bresenham's line algorithm, point-to-segment distance, and Shamos-Hoey intersection detection.
- **Polygons**: Shoelace area formula, ray-casting point-in-polygon tests, and scanline polygon filling.
- **Circles & Ellipses**: Midpoint circle and ellipse algorithms, circumscribed circles of triangles.
- **Transformations**: 3x3 homogeneous transformation matrices (translation, rotation, scale) with inverse mapping and bilinear interpolation.
- **Image Processing**: Edge detection (Sobel-like), connected-component analysis for figure detection, and ROI (Region of Interest) cropping/warping.
- **Visualization**: OpenCV integration for displaying images directly from the application.
- **I/O**: Custom PGM (P2 ASCII) loader and saver, including an ASCII art previewer.

## Compilation

The project uses C++17 and requires **OpenCV 4** for visualization.

```bash
g++ -std=c++17 -O2 -Wall -o geom main.cpp $(pkg-config --cflags --libs opencv4)
```

## Usage

Run the compiled binary to access the interactive menu:

```bash
./geom
```

The menu allows you to:
1. Load or generate test images.
2. Apply geometric transformations.
3. Draw primitives (lines, circles, polygons).
4. Perform image analysis (edge detection, figure classification).
5. Preview results in the terminal using ASCII art.

## File Format

Supported format is **PGM (P2 ASCII)**. If you have images in other formats, convert them to PGM before loading.

## Author

**Miguel Flechas**
