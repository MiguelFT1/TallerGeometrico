# Geometric Image Processor

A high-performance C++17 library for geometric image processing with zero external dependencies. This project implements core geometric algorithms and image manipulation techniques from scratch, using PGM (Portable Gray Map) as the primary image format.

## Features

- **Points & Vectors**: Distance, dot product, cross product, and midpoints.
- **Lines & Segments**: Bresenham's line algorithm, point-to-segment distance, and Shamos-Hoey intersection detection.
- **Polygons**: Shoelace area formula, ray-casting point-in-polygon tests, and scanline polygon filling.
- **Circles & Ellipses**: Midpoint circle and ellipse algorithms, circumscribed circles of triangles.
- **Transformations**: 3x3 homogeneous transformation matrices (translation, rotation, scale) with inverse mapping and bilinear interpolation.
- **Image Processing**: Edge detection (Sobel-like), connected-component analysis for figure detection, and ROI (Region of Interest) cropping/warping.
- **I/O**: Custom PGM (P2 ASCII) loader and saver, including an ASCII art previewer.

## Compilation

The project uses standard C++17 and can be compiled with `g++` or any modern C++ compiler.

```bash
g++ -std=c++17 -O2 -Wall -o geom main.cpp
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
