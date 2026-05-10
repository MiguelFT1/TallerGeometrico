// ============================================================
//  Geometric Image Processor — C++17
//  Algoritmos: implementados desde cero  (sin OpenCV)
//  Visualizacion: OpenCV solo para display
//  Compile:
//    g++ -std=c++17 -O2 -Wall -o geom main.cpp \
//        $(pkg-config --cflags --libs opencv4)
// ============================================================
#include <iostream>
#include <fstream>
#include <vector>
#include <cmath>
#include <string>
#include <opencv2/opencv.hpp>

using namespace std;

// ────────────────────────────────────────────────────────────
//  Constants & tiny helpers  (no <algorithm> or <cstdlib>)
// ────────────────────────────────────────────────────────────
static const double PI = acos(-1.0);

template<typename T> static T mymin(T a, T b) { return a < b ? a : b; }
template<typename T> static T mymax(T a, T b) { return a > b ? a : b; }
template<typename T> static T myabs(T x)       { return x < 0 ? -x : x; }

// Insertion sort — used only for small scanline intersection arrays
static void insertionSort(vector<int>& v) {
    for (int i = 1; i < (int)v.size(); ++i) {
        int key = v[i], j = i - 1;
        while (j >= 0 && v[j] > key) { v[j + 1] = v[j]; --j; }
        v[j + 1] = key;
    }
}

// ────────────────────────────────────────────────────────────
//  Core structs
// ────────────────────────────────────────────────────────────
struct Point2D { double x, y; };

struct Mat3 {
    double m[3][3];
    // Standard 3×3 matrix multiplication
    Mat3 operator*(const Mat3& o) const {
        Mat3 r{};
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                for (int k = 0; k < 3; ++k)
                    r.m[i][j] += m[i][k] * o.m[k][j];
        return r;
    }
};

struct Circle { Point2D center; double r; };

struct Image {
    int width  = 0;
    int height = 0;
    vector<vector<int>> pixels; // pixels[row][col], values 0–255
};

// ════════════════════════════════════════════════════════════
//  MODULE 1 — Points & Vectors
// ════════════════════════════════════════════════════════════

// Euclidean distance — Pythagorean theorem
double dist(Point2D a, Point2D b) {
    double dx = a.x - b.x, dy = a.y - b.y;
    return sqrt(dx * dx + dy * dy);
}

// Dot product of two 2-D vectors
double dot(Point2D u, Point2D v) {
    return u.x * v.x + u.y * v.y;
}

// 2-D cross product: (B-A) × (C-A); sign = turn direction at B along A→B→C
double cross(Point2D A, Point2D B, Point2D C) {
    return (B.x - A.x) * (C.y - A.y) - (B.y - A.y) * (C.x - A.x);
}

// Midpoint of segment AB
Point2D midpoint(Point2D a, Point2D b) {
    return { (a.x + b.x) * 0.5, (a.y + b.y) * 0.5 };
}

// Translate point p by (dx, dy)
Point2D translate_point(Point2D p, double dx, double dy) {
    return { p.x + dx, p.y + dy };
}

// ════════════════════════════════════════════════════════════
//  MODULE 5 — forward declarations (needed by modules below)
// ════════════════════════════════════════════════════════════
Mat3    makeTranslation(double tx, double ty);
Mat3    makeRotation(double angleDeg);
Mat3    makeScale(double sx, double sy);
Point2D applyMat(Mat3 M, Point2D p);
Mat3    invert3x3(Mat3 M);

// ════════════════════════════════════════════════════════════
//  MODULE 2 — Lines & Segments
// ════════════════════════════════════════════════════════════

// Bounds-checked single pixel write
static void setPixel(Image& img, int x, int y, int color) {
    if (x >= 0 && x < img.width && y >= 0 && y < img.height)
        img.pixels[y][x] = color;
}

// Bresenham's line algorithm — integer arithmetic only, no floating point in loop
void bresenham(Image& img, Point2D a, Point2D b, int color) {
    int x0 = (int)a.x, y0 = (int)a.y;
    int x1 = (int)b.x, y1 = (int)b.y;
    int dx = myabs(x1 - x0), dy = myabs(y1 - y0);
    int sx = (x0 < x1) ? 1 : -1;
    int sy = (y0 < y1) ? 1 : -1;
    int err = dx - dy;
    for (;;) {
        setPixel(img, x0, y0, color);
        if (x0 == x1 && y0 == y1) break;
        int e2 = 2 * err;
        if (e2 > -dy) { err -= dy; x0 += sx; }
        if (e2 <  dx) { err += dx; y0 += sy; }
    }
}

// Project P onto segment AB, clamp t∈[0,1], return distance — parametric projection
double distPointToSegment(Point2D p, Point2D a, Point2D b) {
    Point2D ab = { b.x - a.x, b.y - a.y };
    Point2D ap = { p.x - a.x, p.y - a.y };
    double len2 = dot(ab, ab);
    if (len2 == 0.0) return dist(p, a); // degenerate zero-length segment
    double t = dot(ap, ab) / len2;
    t = mymax(0.0, mymin(1.0, t));
    Point2D closest = { a.x + t * ab.x, a.y + t * ab.y };
    return dist(p, closest);
}

// Helper: is P on segment [A,B]? (assumes collinearity)
static bool onSegment(Point2D p, Point2D a, Point2D b) {
    return mymin(a.x, b.x) <= p.x && p.x <= mymax(a.x, b.x) &&
           mymin(a.y, b.y) <= p.y && p.y <= mymax(a.y, b.y);
}

// Shamos-Hoey segment intersection with full collinear edge-case handling
bool segmentsIntersect(Point2D a, Point2D b, Point2D c, Point2D d) {
    double d1 = cross(c, d, a), d2 = cross(c, d, b);
    double d3 = cross(a, b, c), d4 = cross(a, b, d);
    if (((d1 > 0 && d2 < 0) || (d1 < 0 && d2 > 0)) &&
        ((d3 > 0 && d4 < 0) || (d3 < 0 && d4 > 0)))
        return true;
    if (d1 == 0.0 && onSegment(a, c, d)) return true;
    if (d2 == 0.0 && onSegment(b, c, d)) return true;
    if (d3 == 0.0 && onSegment(c, a, b)) return true;
    if (d4 == 0.0 && onSegment(d, a, b)) return true;
    return false;
}

// Sobel-like edge detection: magnitude = |dx| + |dy|, binarised at threshold
void detectEdges(const Image& src, Image& dst, int threshold) {
    dst.width  = src.width;
    dst.height = src.height;
    dst.pixels.assign(src.height, vector<int>(src.width, 0));
    for (int r = 1; r < src.height - 1; ++r) {
        for (int c = 1; c < src.width - 1; ++c) {
            int dx = src.pixels[r][c + 1] - src.pixels[r][c - 1];
            int dy = src.pixels[r + 1][c] - src.pixels[r - 1][c];
            int mag = myabs(dx) + myabs(dy);
            dst.pixels[r][c] = (mag > threshold) ? 255 : 0;
        }
    }
}

// ════════════════════════════════════════════════════════════
//  MODULE 3 — Polygons
// ════════════════════════════════════════════════════════════

// Shoelace (Gauss) formula for polygon area
double polygonArea(const vector<Point2D>& poly) {
    int n = (int)poly.size();
    if (n < 3) return 0.0;
    double area = 0.0;
    for (int i = 0; i < n; ++i) {
        int j = (i + 1) % n;
        area += poly[i].x * poly[j].y - poly[j].x * poly[i].y;
    }
    return myabs(area) * 0.5;
}

// Ray-casting point-in-polygon test — O(n) winding-correct crossing count
bool pointInPolygon(Point2D p, const vector<Point2D>& poly) {
    int n = (int)poly.size(), crossings = 0;
    for (int i = 0; i < n; ++i) {
        Point2D a = poly[i], b = poly[(i + 1) % n];
        if ((a.y <= p.y && b.y > p.y) || (b.y <= p.y && a.y > p.y)) {
            double xInt = a.x + (p.y - a.y) / (b.y - a.y) * (b.x - a.x);
            if (p.x < xInt) ++crossings;
        }
    }
    return (crossings & 1) == 1;
}

// Scanline polygon fill — finds all edge x-intersections per row, fills between pairs
void fillPolygon(Image& img, const vector<Point2D>& poly, int color) {
    int n = (int)poly.size();
    if (n < 3) return;
    double ymin = poly[0].y, ymax = poly[0].y;
    for (auto& p : poly) { ymin = mymin(ymin, p.y); ymax = mymax(ymax, p.y); }
    int rowMin = mymax(0, (int)ymin);
    int rowMax = mymin(img.height - 1, (int)ymax);
    for (int y = rowMin; y <= rowMax; ++y) {
        vector<int> xs;
        for (int i = 0; i < n; ++i) {
            Point2D a = poly[i], b = poly[(i + 1) % n];
            if (myabs(b.y - a.y) < 1e-9) continue; // skip horizontal edges
            if ((a.y <= y && b.y > y) || (b.y <= y && a.y > y)) {
                int x = (int)(a.x + (y - a.y) / (b.y - a.y) * (b.x - a.x));
                xs.push_back(x);
            }
        }
        insertionSort(xs);
        for (int k = 0; k + 1 < (int)xs.size(); k += 2) {
            int xStart = mymax(0, xs[k]);
            int xEnd   = mymin(img.width - 1, xs[k + 1]);
            for (int x = xStart; x <= xEnd; ++x)
                img.pixels[y][x] = color;
        }
    }
}

// Draw polygon outline — Bresenham for each edge
void drawPolygon(Image& img, const vector<Point2D>& poly, int color) {
    int n = (int)poly.size();
    for (int i = 0; i < n; ++i)
        bresenham(img, poly[i], poly[(i + 1) % n], color);
}

// ════════════════════════════════════════════════════════════
//  MODULE 4 — Circles & Ellipses
// ════════════════════════════════════════════════════════════

// Midpoint circle algorithm — 8-way symmetry, integer arithmetic only
void drawCircle(Image& img, Point2D center, int r, int color) {
    int cx = (int)center.x, cy = (int)center.y;
    int x = 0, y = r, d = 1 - r;
    while (x <= y) {
        setPixel(img, cx + x, cy + y, color); setPixel(img, cx - x, cy + y, color);
        setPixel(img, cx + x, cy - y, color); setPixel(img, cx - x, cy - y, color);
        setPixel(img, cx + y, cy + x, color); setPixel(img, cx - y, cy + x, color);
        setPixel(img, cx + y, cy - x, color); setPixel(img, cx - y, cy - x, color);
        if (d < 0) { d += 2 * x + 3; }
        else       { d += 2 * (x - y) + 5; --y; }
        ++x;
    }
}

// Midpoint ellipse — two-region approach, long long to prevent overflow
void drawEllipse(Image& img, Point2D center, int rx, int ry, int color) {
    int cx = (int)center.x, cy = (int)center.y;
    auto plot4 = [&](int x, int y) {
        setPixel(img, cx + x, cy + y, color); setPixel(img, cx - x, cy + y, color);
        setPixel(img, cx + x, cy - y, color); setPixel(img, cx - x, cy - y, color);
    };
    long long rx2 = (long long)rx * rx, ry2 = (long long)ry * ry;
    int x = 0, y = ry;
    // Region 1: step in x while slope magnitude < 1
    long long d1 = ry2 - rx2 * ry + rx2 / 4;
    while (2 * ry2 * x < 2 * rx2 * y) {
        plot4(x, y);
        long long inc = ry2 * (2 * x + 3);
        if (d1 < 0) { d1 += inc; }
        else        { d1 += inc - 2 * rx2 * (y - 1); --y; }
        ++x;
    }
    // Region 2: step in y while y >= 0
    long long d2 = ry2 * ((long long)x * x + x) +
                   rx2 * ((long long)(y - 1) * (y - 1)) - rx2 * ry2;
    while (y >= 0) {
        plot4(x, y);
        long long incy = rx2 * (3 - 2 * y);
        if (d2 > 0) { d2 += incy; }
        else        { d2 += ry2 * (2 * x + 2) + incy; ++x; }
        --y;
    }
}

// Point inside or on circle boundary
bool pointInCircle(Point2D p, Point2D center, double r) {
    return dist(p, center) <= r;
}

// Circumscribed circle of triangle ABC — perpendicular-bisectors linear system
Circle circumscribedCircle(Point2D A, Point2D B, Point2D C) {
    double a1 = 2.0 * (B.x - A.x), b1 = 2.0 * (B.y - A.y);
    double c1 = B.x*B.x - A.x*A.x + B.y*B.y - A.y*A.y;
    double a2 = 2.0 * (C.x - A.x), b2 = 2.0 * (C.y - A.y);
    double c2 = C.x*C.x - A.x*A.x + C.y*C.y - A.y*A.y;
    double det = a1 * b2 - a2 * b1;
    if (myabs(det) < 1e-9) {
        cout << "[Error] Degenerate triangle (collinear points) — no circumscribed circle.\n";
        return { {0.0, 0.0}, 0.0 };
    }
    double h = (c1 * b2 - c2 * b1) / det;
    double k = (a1 * c2 - a2 * c1) / det;
    return { {h, k}, dist({h, k}, A) };
}

// ════════════════════════════════════════════════════════════
//  MODULE 5 — Geometric Transformations (3×3 homogeneous)
// ════════════════════════════════════════════════════════════

// Return 3×3 identity matrix
static Mat3 identity3() {
    Mat3 m{};
    m.m[0][0] = m.m[1][1] = m.m[2][2] = 1.0;
    return m;
}

// Translation matrix T(tx, ty)
Mat3 makeTranslation(double tx, double ty) {
    Mat3 m = identity3();
    m.m[0][2] = tx; m.m[1][2] = ty;
    return m;
}

// Rotation matrix R(θ) — angle in degrees, converted to radians internally
Mat3 makeRotation(double angleDeg) {
    double rad = angleDeg * PI / 180.0;
    double c = cos(rad), s = sin(rad);
    Mat3 m = identity3();
    m.m[0][0] =  c; m.m[0][1] = -s;
    m.m[1][0] =  s; m.m[1][1] =  c;
    return m;
}

// Scale matrix S(sx, sy)
Mat3 makeScale(double sx, double sy) {
    Mat3 m = identity3();
    m.m[0][0] = sx; m.m[1][1] = sy;
    return m;
}

// Apply homogeneous 3×3 transform to a 2-D point
Point2D applyMat(Mat3 M, Point2D p) {
    return {
        M.m[0][0] * p.x + M.m[0][1] * p.y + M.m[0][2],
        M.m[1][0] * p.x + M.m[1][1] * p.y + M.m[1][2]
    };
}

// 3×3 matrix inverse — cofactor / adjugate method
Mat3 invert3x3(Mat3 M) {
    double m00=M.m[0][0], m01=M.m[0][1], m02=M.m[0][2];
    double m10=M.m[1][0], m11=M.m[1][1], m12=M.m[1][2];
    double m20=M.m[2][0], m21=M.m[2][1], m22=M.m[2][2];
    // Cofactors (signed 2×2 minors)
    double c00 =  (m11*m22 - m12*m21);
    double c01 = -(m10*m22 - m12*m20);
    double c02 =  (m10*m21 - m11*m20);
    double c10 = -(m01*m22 - m02*m21);
    double c11 =  (m00*m22 - m02*m20);
    double c12 = -(m00*m21 - m01*m20);
    double c20 =  (m01*m12 - m02*m11);
    double c21 = -(m00*m12 - m02*m10);
    double c22 =  (m00*m11 - m01*m10);
    double det = m00*c00 + m01*c01 + m02*c02;
    if (myabs(det) < 1e-9) {
        cout << "[Warning] Singular matrix — returning identity.\n";
        return identity3();
    }
    Mat3 inv{};
    // Adjugate = transpose of cofactor matrix
    inv.m[0][0]=c00/det; inv.m[0][1]=c10/det; inv.m[0][2]=c20/det;
    inv.m[1][0]=c01/det; inv.m[1][1]=c11/det; inv.m[1][2]=c21/det;
    inv.m[2][0]=c02/det; inv.m[2][1]=c12/det; inv.m[2][2]=c22/det;
    return inv;
}

// Bilinear interpolation — returns pixel value at fractional source coordinate
static int bilinearSample(const Image& src, double sx, double sy) {
    int x0 = (int)floor(sx), y0 = (int)floor(sy);
    int x1 = x0 + 1,        y1 = y0 + 1;
    if (x0 < 0 || x1 >= src.width || y0 < 0 || y1 >= src.height) return 0;
    double dx = sx - x0, dy = sy - y0;
    double val = (1-dx)*(1-dy)*src.pixels[y0][x0]
               +    dx *(1-dy)*src.pixels[y0][x1]
               + (1-dx)*   dy *src.pixels[y1][x0]
               +    dx *   dy *src.pixels[y1][x1];
    return (int)val;
}

// Inverse-warp entire image through M, bilinear interpolation
Image applyTransformToImage(const Image& src, Mat3 M) {
    Mat3 inv = invert3x3(M);
    Image dst;
    dst.width = src.width; dst.height = src.height;
    dst.pixels.assign(src.height, vector<int>(src.width, 0));
    for (int r = 0; r < dst.height; ++r)
        for (int c = 0; c < dst.width; ++c) {
            Point2D sp = applyMat(inv, { (double)c, (double)r });
            dst.pixels[r][c] = bilinearSample(src, sp.x, sp.y);
        }
    return dst;
}

// ════════════════════════════════════════════════════════════
//  MODULE 6 — Image Processing
// ════════════════════════════════════════════════════════════

// Crop bounding-box sub-image, keeping only pixels inside polygon
Image cropROI(const Image& src, const vector<Point2D>& poly) {
    if ((int)poly.size() < 3) {
        cout << "[Error] Need at least 3 points for a polygon ROI.\n";
        return {};
    }
    double xmin=src.width, xmax=0, ymin=src.height, ymax=0;
    for (auto& p : poly) {
        xmin=mymin(xmin,p.x); xmax=mymax(xmax,p.x);
        ymin=mymin(ymin,p.y); ymax=mymax(ymax,p.y);
    }
    int x0=(int)xmin, y0=(int)ymin;
    int w = mymax(1, (int)xmax - x0 + 1);
    int h = mymax(1, (int)ymax - y0 + 1);
    Image dst;
    dst.width = w; dst.height = h;
    dst.pixels.assign(h, vector<int>(w, 0));
    for (int r = y0; r <= (int)ymax; ++r)
        for (int c = x0; c <= (int)xmax; ++c) {
            if (r < 0 || r >= src.height || c < 0 || c >= src.width) continue;
            if (pointInPolygon({ (double)c, (double)r }, poly))
                dst.pixels[r - y0][c - x0] = src.pixels[r][c];
        }
    return dst;
}

// Inverse-warp only pixels inside polygon; rest of image copied unchanged
Image applyTransformToROI(const Image& src, const vector<Point2D>& poly, Mat3 M) {
    Image dst = src;
    Mat3 inv = invert3x3(M);
    for (int r = 0; r < src.height; ++r)
        for (int c = 0; c < src.width; ++c)
            if (pointInPolygon({ (double)c, (double)r }, poly)) {
                Point2D sp = applyMat(inv, { (double)c, (double)r });
                dst.pixels[r][c] = bilinearSample(src, sp.x, sp.y);
            }
    return dst;
}

// BFS connected-component figure detection — reports bbox, centroid, circularity, class
void detectFigures(const Image& src) {
    int W = src.width, H = src.height;
    vector<vector<bool>> visited(H, vector<bool>(W, false));
    static const int dr4[4] = { -1, 1,  0, 0 };
    static const int dc4[4] = {  0, 0, -1, 1 };
    int figIdx = 0;

    for (int sr = 0; sr < H; ++sr) {
        for (int sc = 0; sc < W; ++sc) {
            if (visited[sr][sc] || src.pixels[sr][sc] >= 128) continue;
            // BFS: encode pixel as r*W+c, use vector as queue with head index
            vector<int> q;
            q.push_back(sr * W + sc);
            visited[sr][sc] = true;
            int head = 0;
            int minR=H, maxR=0, minC=W, maxC=0;
            double sumR=0.0, sumC=0.0;
            int area=0, perim=0;
            while (head < (int)q.size()) {
                int code = q[head++];
                int row = code / W, col = code % W;
                ++area; sumR += row; sumC += col;
                minR=mymin(minR,row); maxR=mymax(maxR,row);
                minC=mymin(minC,col); maxC=mymax(maxC,col);
                bool boundary = false;
                for (int d = 0; d < 4; ++d) {
                    int nr = row + dr4[d], nc = col + dc4[d];
                    if (nr < 0 || nr >= H || nc < 0 || nc >= W ||
                        src.pixels[nr][nc] >= 128) {
                        boundary = true;
                    } else if (!visited[nr][nc]) {
                        visited[nr][nc] = true;
                        q.push_back(nr * W + nc);
                    }
                }
                if (boundary) ++perim;
            }
            if (area < 4) continue; // ignore noise specks
            double centX = sumC / area, centY = sumR / area;
            double circ  = (perim > 0)
                ? 4.0 * PI * area / ((double)perim * perim) : 0.0;
            int bbW = maxC - minC + 1, bbH = maxR - minR + 1;
            // Solid rectangles reach ~0.79; true digital circles exceed 0.85
            string type;
            if (circ > 0.85)
                type = "Circle";
            else if (myabs(bbW - bbH) < (int)(0.5 * mymax(bbW, bbH)))
                type = "Rectangle / Square";
            else
                type = "Other";
            ++figIdx;
            cout << "Figure " << figIdx << ":\n"
                 << "  BBox:        (" << minC << "," << minR
                 <<                ") — (" << maxC << "," << maxR << ")\n"
                 << "  Centroid:    (" << centX << ", " << centY << ")\n"
                 << "  Area:        " << area  << " px\n"
                 << "  Perimeter:   " << perim << " px\n"
                 << "  Circularity: " << circ  << "\n"
                 << "  Class:       " << type  << "\n\n";
        }
    }
    if (figIdx == 0)
        cout << "No dark figures found (foreground threshold: pixel < 128).\n";
}

// ════════════════════════════════════════════════════════════
//  I/O — PGM Format (P2 ASCII, parsed from scratch)
// ════════════════════════════════════════════════════════════

// Read next integer from PGM stream, skipping '#' comment lines
static int readPGMToken(ifstream& f) {
    char c;
    while (f.get(c)) {
        if (c == '#') { string line; getline(f, line); continue; }
        if (c >= '0' && c <= '9') { f.putback(c); int n; f >> n; return n; }
    }
    return -1;
}

// Parse P2 ASCII PGM file
Image loadPGM(const string& filename) {
    ifstream f(filename);
    if (!f) { cout << "[Error] Cannot open: " << filename << "\n"; return {}; }
    string magic;
    f >> magic;
    if (magic != "P2") {
        cout << "[Error] Only P2 ASCII PGM supported (got '" << magic << "').\n";
        return {};
    }
    int w      = readPGMToken(f);
    int h      = readPGMToken(f);
    int maxval = readPGMToken(f);
    if (w <= 0 || h <= 0 || maxval <= 0) {
        cout << "[Error] Invalid PGM header.\n"; return {};
    }
    Image img;
    img.width = w; img.height = h;
    img.pixels.resize(h, vector<int>(w));
    for (int r = 0; r < h; ++r)
        for (int c = 0; c < w; ++c)
            f >> img.pixels[r][c];
    cout << "Loaded '" << filename << "' (" << w << " x " << h << ")\n";
    return img;
}

// Write P2 ASCII PGM file
void savePGM(const Image& img, const string& filename) {
    ofstream f(filename);
    if (!f) { cout << "[Error] Cannot write: " << filename << "\n"; return; }
    f << "P2\n" << img.width << " " << img.height << "\n255\n";
    for (int r = 0; r < img.height; ++r) {
        for (int c = 0; c < img.width; ++c) {
            if (c) f << ' ';
            f << img.pixels[r][c];
        }
        f << '\n';
    }
    cout << "Saved '" << filename << "'\n";
}

// ASCII art preview — maps 0-255 to 10-char ramp " .:-=+*#%@"
void printImageASCII(const Image& img, int maxW = 60) {
    const string chars = " .:-=+*#%@";
    int step = mymax(1, img.width / maxW);
    for (int r = 0; r < img.height; r += step * 2) {
        for (int c = 0; c < img.width; c += step) {
            int pix = img.pixels[r][c];
            int idx = mymax(0, mymin(9, (int)((1.0 - pix / 255.0) * 9.0)));
            cout << chars[idx];
        }
        cout << '\n';
    }
}

// ════════════════════════════════════════════════════════════
//  Test Image Generator
// ════════════════════════════════════════════════════════════

// Programmatically create 200×200 white image: filled black rectangle + filled circle
Image generateTestImage() {
    Image img;
    img.width = 200; img.height = 200;
    img.pixels.assign(200, vector<int>(200, 255));
    // Filled black rectangle (30,30)–(110,90)
    vector<Point2D> rect = {{30,30},{110,30},{110,90},{30,90}};
    fillPolygon(img, rect, 0);
    drawPolygon(img, rect, 0);
    // Filled black circle: center (150,140), radius 35
    Point2D cc = {150.0, 140.0};
    for (int r = 105; r <= 175; ++r)
        for (int c = 115; c <= 185; ++c)
            if (r >= 0 && r < 200 && c >= 0 && c < 200)
                if (pointInCircle({(double)c, (double)r}, cc, 35.0))
                    img.pixels[r][c] = 0;
    drawCircle(img, cc, 35, 0);
    return img;
}

// ════════════════════════════════════════════════════════════
//  Visualizacion con OpenCV  (solo display, ningun algoritmo aqui)
// ════════════════════════════════════════════════════════════

static const string WIN = "Procesador Geometrico de Imagenes";

// Convierte Image → cv::Mat 8-bit gris, escala para comodidad y muestra
static void showImage(const Image& img, const string& label = "") {
    if (img.width <= 0 || img.height <= 0) return;

    // 1. Convertir nuestra Image a cv::Mat escala de grises
    cv::Mat gray(img.height, img.width, CV_8UC1);
    for (int r = 0; r < img.height; ++r)
        for (int c = 0; c < img.width; ++c)
            gray.at<uchar>(r, c) = (uchar)mymax(0, mymin(255, img.pixels[r][c]));

    // 2. Escalar para visualizacion comoda (minimo 500 px de ancho)
    double sc = mymax(1.0, 500.0 / img.width);
    cv::Mat display;
    cv::resize(gray, display, cv::Size(), sc, sc,
               sc > 1.0 ? cv::INTER_NEAREST : cv::INTER_LINEAR);

    // 3. Pasar a BGR para poder dibujar texto en color
    cv::Mat bgr;
    cv::cvtColor(display, bgr, cv::COLOR_GRAY2BGR);

    // 4. Etiqueta de operacion en la esquina inferior izquierda
    if (!label.empty())
        cv::putText(bgr, label, {8, bgr.rows - 8},
                    cv::FONT_HERSHEY_SIMPLEX, 0.55,
                    cv::Scalar(0, 220, 0), 1, cv::LINE_AA);

    cv::imshow(WIN, bgr);
    cout << "  [Ventana actualizada: \"" << label
         << "\" — presiona cualquier tecla en la ventana para continuar]\n";
    cv::waitKey(0);
}

// Muestra la imagen con anotaciones de figuras detectadas:
//   rectangulos verdes = bounding box,  cruces rojas = centroide,
//   texto amarillo = indice + clase
static void showFiguresOverlay(const Image& src) {
    if (src.width <= 0 || src.height <= 0) return;

    // ── BFS para colectar datos (igual logica que detectFigures) ──
    struct Fig { int minR,maxR,minC,maxC; double cx,cy,circ; string tipo; };
    vector<Fig> figs;
    int W = src.width, H = src.height;
    vector<vector<bool>> vis(H, vector<bool>(W, false));
    static const int DR[4] = {-1,1,0,0};
    static const int DC[4] = { 0,0,-1,1};

    for (int sr = 0; sr < H; ++sr) {
        for (int sc2 = 0; sc2 < W; ++sc2) {
            if (vis[sr][sc2] || src.pixels[sr][sc2] >= 128) continue;
            vector<int> q; q.push_back(sr*W+sc2); vis[sr][sc2]=true;
            int head=0, minR=H,maxR=0,minC=W,maxC=0, area=0, perim=0;
            double sumR=0, sumC=0;
            while (head < (int)q.size()) {
                int code=q[head++], row=code/W, col=code%W;
                ++area; sumR+=row; sumC+=col;
                minR=mymin(minR,row); maxR=mymax(maxR,row);
                minC=mymin(minC,col); maxC=mymax(maxC,col);
                bool bnd=false;
                for (int d=0;d<4;++d) {
                    int nr=row+DR[d], nc=col+DC[d];
                    if (nr<0||nr>=H||nc<0||nc>=W||src.pixels[nr][nc]>=128) bnd=true;
                    else if (!vis[nr][nc]) { vis[nr][nc]=true; q.push_back(nr*W+nc); }
                }
                if (bnd) ++perim;
            }
            if (area < 4) continue;
            double centX=sumC/area, centY=sumR/area;
            double circ=(perim>0) ? 4.0*PI*area/((double)perim*perim) : 0.0;
            int bbW=maxC-minC+1, bbH=maxR-minR+1;
            string tipo = (circ>0.85) ? "Circulo" :
                          (myabs(bbW-bbH)<(int)(0.5*mymax(bbW,bbH))) ? "Rect/Cuad" : "Otro";
            figs.push_back({minR,maxR,minC,maxC,centX,centY,circ,tipo});
        }
    }

    // ── Construir imagen escalada en color ──
    cv::Mat gray(H, W, CV_8UC1);
    for (int r=0;r<H;++r)
        for (int c=0;c<W;++c)
            gray.at<uchar>(r,c)=(uchar)mymax(0,mymin(255,src.pixels[r][c]));
    double sc = mymax(1.0, 500.0/W);
    cv::Mat scaled, bgr;
    cv::resize(gray, scaled, cv::Size(), sc, sc,
               sc>1.0?cv::INTER_NEAREST:cv::INTER_LINEAR);
    cv::cvtColor(scaled, bgr, cv::COLOR_GRAY2BGR);

    // ── Dibujar anotaciones ──
    for (int i=0; i<(int)figs.size(); ++i) {
        auto& f = figs[i];
        cv::Point pt1((int)(f.minC*sc), (int)(f.minR*sc));
        cv::Point pt2((int)(f.maxC*sc), (int)(f.maxR*sc));
        cv::Point cen((int)(f.cx*sc),   (int)(f.cy*sc));
        cv::rectangle(bgr, pt1, pt2, {0,255,0}, 1);                 // bbox verde
        cv::drawMarker(bgr, cen, {0,0,255}, cv::MARKER_CROSS, 12, 2); // centroide rojo
        string lbl = to_string(i+1)+": "+f.tipo;
        cv::putText(bgr, lbl, {pt1.x, mymax(12,pt1.y-4)},
                    cv::FONT_HERSHEY_SIMPLEX, 0.45, {0,220,255}, 1, cv::LINE_AA);
    }

    cv::imshow(WIN, bgr);
    cout << "  [" << figs.size()
         << " figura(s) marcada(s) — presiona cualquier tecla en la ventana]\n";
    cv::waitKey(0);
}

// ════════════════════════════════════════════════════════════
//  Helpers de menu compartidos
// ════════════════════════════════════════════════════════════

static bool ensureLoaded(const Image& img) {
    if (img.width == 0) {
        cout << "  [Error] No hay imagen cargada. Ve a IMAGEN → Cargar primero.\n";
        return false;
    }
    return true;
}

// Pide N vertices y devuelve el poligono
static vector<Point2D> readPolygon() {
    int n;
    cout << "  Numero de vertices: "; cin >> n;
    vector<Point2D> poly(n);
    for (int i = 0; i < n; ++i) {
        cout << "  Vertice " << (i + 1) << " (x y): ";
        cin >> poly[i].x >> poly[i].y;
    }
    return poly;
}

// Selecciona una transformacion y devuelve la matriz
static Mat3 askTransformation() {
    cout << "  Tipo de transformacion:\n"
         << "    [1] Traslacion\n"
         << "    [2] Rotacion (con pivote)\n"
         << "    [3] Escala\n"
         << "  Opcion: ";
    int t; cin >> t;
    if (t == 1) {
        double tx, ty; cout << "  tx ty: "; cin >> tx >> ty;
        return makeTranslation(tx, ty);
    } else if (t == 2) {
        double angle, cx, cy;
        cout << "  Angulo (grados): "; cin >> angle;
        cout << "  Pivote (cx cy): "; cin >> cx >> cy;
        return makeTranslation(cx, cy) * makeRotation(angle) * makeTranslation(-cx, -cy);
    } else {
        double sx, sy; cout << "  sx sy: "; cin >> sx >> sy;
        return makeScale(sx, sy);
    }
}

// Imprime cabecera de seccion
static void printHeader(const string& titulo) {
    cout << "\n══════════════════════════════════════════\n"
         << "  " << titulo << "\n"
         << "══════════════════════════════════════════\n";
}

// Muestra estado de la imagen activa
static void imgStatus(const Image& img) {
    if (img.width > 0)
        cout << "  Imagen activa: " << img.width << " x " << img.height << " px\n\n";
    else
        cout << "  Sin imagen cargada\n\n";
}

// ════════════════════════════════════════════════════════════
//  IMAGEN — Cargar / Guardar / Previsualizar
// ════════════════════════════════════════════════════════════
static void menuImagen(Image& img) {
    for (;;) {
        printHeader("IMAGEN — Cargar / Guardar / Previsualizar");
        imgStatus(img);
        cout << "  [1]  Cargar imagen PGM\n"
             << "  [2]  Previsualizar en ASCII art\n"
             << "  [3]  Guardar imagen PGM\n"
             << "  [0]  <- Volver al menu principal\n"
             << "  Opcion: ";
        int op; cin >> op;
        if (op == 0) break;

        if (op == 1) {
            string fn;
            cout << "  Archivo (o 'test' para imagen de prueba 200x200): "; cin >> fn;
            if (fn == "test") {
                img = generateTestImage();
                cout << "  Imagen de prueba generada: rectangulo negro + circulo negro.\n";
            } else {
                img = loadPGM(fn);
            }
            showImage(img, "Imagen cargada  " + to_string(img.width) + "x" + to_string(img.height));
        } else if (op == 2) {
            if (!ensureLoaded(img)) { cout << "\n"; continue; }
            printImageASCII(img);
            showImage(img, "Preview");
        } else if (op == 3) {
            if (!ensureLoaded(img)) { cout << "\n"; continue; }
            string fn; cout << "  Nombre del archivo de salida: "; cin >> fn;
            savePGM(img, fn);
        } else {
            cout << "  [Error] Opcion invalida.\n";
        }
        cout << "\n";
    }
}

// ════════════════════════════════════════════════════════════
//  MODULO 1 — Puntos y Vectores
// ════════════════════════════════════════════════════════════
static void menuModulo1() {
    for (;;) {
        printHeader("MODULO 1 — Puntos y Vectores");
        cout << "  [1]  Distancia entre dos puntos (Euclidiana)\n"
             << "  [2]  Producto punto  (dot)\n"
             << "  [3]  Producto cruzado 2D  (cross)\n"
             << "  [4]  Punto medio de un segmento\n"
             << "  [5]  Trasladar un punto\n"
             << "  [0]  <- Volver\n"
             << "  Opcion: ";
        int op; cin >> op;
        if (op == 0) break;

        if (op == 1) {
            Point2D a, b;
            cout << "  Punto A (x y): "; cin >> a.x >> a.y;
            cout << "  Punto B (x y): "; cin >> b.x >> b.y;
            cout << "  Distancia = " << dist(a, b) << "\n";

        } else if (op == 2) {
            Point2D u, v;
            cout << "  Vector u (x y): "; cin >> u.x >> u.y;
            cout << "  Vector v (x y): "; cin >> v.x >> v.y;
            cout << "  u · v = " << dot(u, v) << "\n";

        } else if (op == 3) {
            Point2D A, B, C;
            cout << "  Punto A (x y): "; cin >> A.x >> A.y;
            cout << "  Punto B (x y): "; cin >> B.x >> B.y;
            cout << "  Punto C (x y): "; cin >> C.x >> C.y;
            double cr = cross(A, B, C);
            string giro = (cr > 0) ? "giro ANTIHORARIO en B" :
                          (cr < 0) ? "giro HORARIO en B"     : "puntos COLINEALES";
            cout << "  cross(A,B,C) = " << cr << "  ->  " << giro << "\n";

        } else if (op == 4) {
            Point2D a, b;
            cout << "  Punto A (x y): "; cin >> a.x >> a.y;
            cout << "  Punto B (x y): "; cin >> b.x >> b.y;
            Point2D m = midpoint(a, b);
            cout << "  Punto medio = (" << m.x << ", " << m.y << ")\n";

        } else if (op == 5) {
            Point2D p; double dx, dy;
            cout << "  Punto (x y): "; cin >> p.x >> p.y;
            cout << "  Desplazamiento (dx dy): "; cin >> dx >> dy;
            Point2D q = translate_point(p, dx, dy);
            cout << "  Resultado = (" << q.x << ", " << q.y << ")\n";

        } else {
            cout << "  [Error] Opcion invalida.\n";
        }
        cout << "\n";
    }
}

// ════════════════════════════════════════════════════════════
//  MODULO 2 — Lineas y Segmentos
// ════════════════════════════════════════════════════════════
static void menuModulo2(Image& img) {
    for (;;) {
        printHeader("MODULO 2 — Lineas y Segmentos");
        imgStatus(img);
        cout << "  [1]  Dibujar linea  (Bresenham, enteros puros)\n"
             << "  [2]  Distancia de un punto a un segmento\n"
             << "  [3]  Interseccion de segmentos  (Shamos-Hoey)\n"
             << "  [4]  Detectar bordes  (gradiente Sobel-like)\n"
             << "  [0]  <- Volver\n"
             << "  Opcion: ";
        int op; cin >> op;
        if (op == 0) break;

        if (op == 1) {
            if (!ensureLoaded(img)) { cout << "\n"; continue; }
            double x1, y1, x2, y2; int color;
            cout << "  Punto A (x1 y1): "; cin >> x1 >> y1;
            cout << "  Punto B (x2 y2): "; cin >> x2 >> y2;
            cout << "  Color (0-255):    "; cin >> color;
            bresenham(img, {x1, y1}, {x2, y2}, color);
            cout << "  Linea dibujada.\n";
            showImage(img, "Bresenham: (" + to_string((int)x1) + "," + to_string((int)y1)
                           + ") -> (" + to_string((int)x2) + "," + to_string((int)y2) + ")");

        } else if (op == 2) {
            Point2D p, a, b;
            cout << "  Punto P   (x y): "; cin >> p.x >> p.y;
            cout << "  Extremo A (x y): "; cin >> a.x >> a.y;
            cout << "  Extremo B (x y): "; cin >> b.x >> b.y;
            cout << "  Distancia P al segmento AB = "
                 << distPointToSegment(p, a, b) << "\n";

        } else if (op == 3) {
            Point2D a, b, c, d;
            cout << "  Segmento 1 — A (x y): "; cin >> a.x >> a.y;
            cout << "  Segmento 1 — B (x y): "; cin >> b.x >> b.y;
            cout << "  Segmento 2 — C (x y): "; cin >> c.x >> c.y;
            cout << "  Segmento 2 — D (x y): "; cin >> d.x >> d.y;
            bool inter = segmentsIntersect(a, b, c, d);
            double d1 = cross(c,d,a), d2 = cross(c,d,b);
            double d3 = cross(a,b,c), d4 = cross(a,b,d);
            cout << "  Resultado: "
                 << (inter ? "SI se intersectan" : "NO se intersectan") << "\n"
                 << "  cross(C,D,A)=" << d1 << "  cross(C,D,B)=" << d2 << "\n"
                 << "  cross(A,B,C)=" << d3 << "  cross(A,B,D)=" << d4 << "\n";

        } else if (op == 4) {
            if (!ensureLoaded(img)) { cout << "\n"; continue; }
            int threshold;
            cout << "  Umbral (0-255, ej. 30): "; cin >> threshold;
            Image dst;
            detectEdges(img, dst, threshold);
            img = dst;
            cout << "  Bordes detectados. Imagen reemplazada.\n";
            showImage(img, "Deteccion de bordes  umbral=" + to_string(threshold));

        } else {
            cout << "  [Error] Opcion invalida.\n";
        }
        cout << "\n";
    }
}

// ════════════════════════════════════════════════════════════
//  MODULO 3 — Poligonos
// ════════════════════════════════════════════════════════════
static void menuModulo3(Image& img) {
    for (;;) {
        printHeader("MODULO 3 — Poligonos");
        imgStatus(img);
        cout << "  [1]  Dibujar contorno del poligono\n"
             << "  [2]  Rellenar poligono  (scanline fill)\n"
             << "  [3]  Area del poligono  (formula de Shoelace)\n"
             << "  [4]  Punto dentro del poligono?  (Ray Casting)\n"
             << "  [0]  <- Volver\n"
             << "  Opcion: ";
        int op; cin >> op;
        if (op == 0) break;

        if (op == 1) {
            if (!ensureLoaded(img)) { cout << "\n"; continue; }
            vector<Point2D> poly = readPolygon();
            if ((int)poly.size() < 2) { cout << "  [Error] Minimo 2 puntos.\n\n"; continue; }
            int color; cout << "  Color (0-255): "; cin >> color;
            drawPolygon(img, poly, color);
            cout << "  Contorno dibujado.\n";
            showImage(img, "Contorno del poligono  (" + to_string((int)poly.size()) + " vertices)");

        } else if (op == 2) {
            if (!ensureLoaded(img)) { cout << "\n"; continue; }
            vector<Point2D> poly = readPolygon();
            if ((int)poly.size() < 3) { cout << "  [Error] Minimo 3 puntos.\n\n"; continue; }
            int color; cout << "  Color de relleno (0-255): "; cin >> color;
            fillPolygon(img, poly, color);
            drawPolygon(img, poly, color);
            cout << "  Poligono rellenado.\n";
            showImage(img, "Scanline fill  (" + to_string((int)poly.size()) + " vertices)  area=" +
                           to_string((int)polygonArea(poly)) + "px2");

        } else if (op == 3) {
            vector<Point2D> poly = readPolygon();
            cout << "  Area = " << polygonArea(poly) << " px cuadrados\n";

        } else if (op == 4) {
            Point2D p;
            cout << "  Punto a consultar (x y): "; cin >> p.x >> p.y;
            vector<Point2D> poly = readPolygon();
            cout << "  Resultado: "
                 << (pointInPolygon(p, poly) ? "DENTRO del poligono" : "FUERA del poligono")
                 << "\n";

        } else {
            cout << "  [Error] Opcion invalida.\n";
        }
        cout << "\n";
    }
}

// ════════════════════════════════════════════════════════════
//  MODULO 4 — Circulos y Elipses
// ════════════════════════════════════════════════════════════
static void menuModulo4(Image& img) {
    for (;;) {
        printHeader("MODULO 4 — Circulos y Elipses");
        imgStatus(img);
        cout << "  [1]  Dibujar circulo  (Midpoint, simetria 8-vias)\n"
             << "  [2]  Dibujar elipse   (Midpoint, dos regiones)\n"
             << "  [3]  Punto dentro del circulo?\n"
             << "  [4]  Circulo circunscrito de un triangulo\n"
             << "  [0]  <- Volver\n"
             << "  Opcion: ";
        int op; cin >> op;
        if (op == 0) break;

        if (op == 1) {
            if (!ensureLoaded(img)) { cout << "\n"; continue; }
            double cx, cy; int r, color;
            cout << "  Centro (cx cy): "; cin >> cx >> cy;
            cout << "  Radio:          "; cin >> r;
            cout << "  Color (0-255):  "; cin >> color;
            drawCircle(img, {cx, cy}, r, color);
            cout << "  Circulo dibujado.\n";
            showImage(img, "Circulo  centro=(" + to_string((int)cx) + "," + to_string((int)cy)
                           + ")  r=" + to_string(r));

        } else if (op == 2) {
            if (!ensureLoaded(img)) { cout << "\n"; continue; }
            double cx, cy; int rx, ry, color;
            cout << "  Centro (cx cy): "; cin >> cx >> cy;
            cout << "  Radio X (rx):   "; cin >> rx;
            cout << "  Radio Y (ry):   "; cin >> ry;
            cout << "  Color (0-255):  "; cin >> color;
            drawEllipse(img, {cx, cy}, rx, ry, color);
            cout << "  Elipse dibujada.\n";
            showImage(img, "Elipse  centro=(" + to_string((int)cx) + "," + to_string((int)cy)
                           + ")  rx=" + to_string(rx) + "  ry=" + to_string(ry));

        } else if (op == 3) {
            Point2D p, center; double r;
            cout << "  Punto a consultar (x y):      "; cin >> p.x >> p.y;
            cout << "  Centro del circulo (cx cy):   "; cin >> center.x >> center.y;
            cout << "  Radio:                        "; cin >> r;
            double d = dist(p, center);
            cout << "  Distancia al centro: " << d << "   Radio: " << r << "\n"
                 << "  Resultado: "
                 << (d <= r ? "DENTRO del circulo" : "FUERA del circulo") << "\n";

        } else if (op == 4) {
            Point2D A, B, C;
            cout << "  Vertice A (x y): "; cin >> A.x >> A.y;
            cout << "  Vertice B (x y): "; cin >> B.x >> B.y;
            cout << "  Vertice C (x y): "; cin >> C.x >> C.y;
            Circle cc = circumscribedCircle(A, B, C);
            if (cc.r > 0) {
                cout << "  Centro = (" << cc.center.x << ", " << cc.center.y << ")\n"
                     << "  Radio  = " << cc.r << "\n";
                // Visualizar: dibujar el triangulo y el circulo sobre la imagen si existe
                if (img.width > 0) {
                    Image tmp = img;
                    vector<Point2D> tri = {A, B, C};
                    drawPolygon(tmp, tri, 80);
                    drawCircle(tmp, cc.center, (int)cc.r, 80);
                    showImage(tmp, "Circulo circunscrito  r=" + to_string((int)cc.r));
                }
            }

        } else {
            cout << "  [Error] Opcion invalida.\n";
        }
        cout << "\n";
    }
}

// ════════════════════════════════════════════════════════════
//  MODULO 5 — Transformaciones Geometricas
// ════════════════════════════════════════════════════════════
static void menuModulo5(Image& img) {
    for (;;) {
        printHeader("MODULO 5 — Transformaciones Geometricas");
        imgStatus(img);
        cout << "  [1]  Aplicar traslacion  (imagen completa)\n"
             << "  [2]  Aplicar rotacion    (imagen o poligono)\n"
             << "  [3]  Aplicar escala      (imagen completa)\n"
             << "  [0]  <- Volver\n"
             << "  Opcion: ";
        int op; cin >> op;
        if (op == 0) break;

        if (op == 1) {
            if (!ensureLoaded(img)) { cout << "\n"; continue; }
            double tx, ty;
            cout << "  Desplazamiento tx ty: "; cin >> tx >> ty;
            img = applyTransformToImage(img, makeTranslation(tx, ty));
            cout << "  Traslacion aplicada.\n";
            showImage(img, "Traslacion  tx=" + to_string((int)tx) + "  ty=" + to_string((int)ty));

        } else if (op == 2) {
            if (!ensureLoaded(img)) { cout << "\n"; continue; }
            cout << "  Que deseas rotar?\n"
                 << "    [1] Imagen completa (pivote = centro de la imagen)\n"
                 << "    [2] Poligono / forma especifica\n"
                 << "  Opcion: ";
            int target; cin >> target;

            if (target == 1) {
                double angle;
                cout << "  Angulo en grados: "; cin >> angle;
                double cx = img.width  / 2.0;
                double cy = img.height / 2.0;
                Mat3 M = makeTranslation(cx,cy) * makeRotation(angle) * makeTranslation(-cx,-cy);
                img = applyTransformToImage(img, M);
                cout << "  Imagen rotada " << angle
                     << " grados alrededor de (" << cx << ", " << cy << ").\n";
                showImage(img, "Rotacion  " + to_string((int)angle) + " grados (imagen completa)");
            } else {
                vector<Point2D> poly = readPolygon();
                if (poly.empty()) { cout << "\n"; continue; }
                double cx = 0, cy = 0;
                char isRect;
                cout << "  Es un rectangulo o cuadrado? (s/n): "; cin >> isRect;
                if (isRect == 's' || isRect == 'S') {
                    for (auto& p : poly) { cx += p.x; cy += p.y; }
                    cx /= poly.size(); cy /= poly.size();
                    cout << "  Centroide automatico: (" << cx << ", " << cy << ")\n";
                    char confirm;
                    cout << "  Usar este pivote? (s = si, n = cambiar): "; cin >> confirm;
                    if (confirm == 'n' || confirm == 'N') {
                        cout << "  Nuevo pivote (cx cy): "; cin >> cx >> cy;
                    }
                } else {
                    cout << "  Pivote de rotacion (cx cy): "; cin >> cx >> cy;
                }
                double angle; cout << "  Angulo en grados: "; cin >> angle;
                int color;   cout << "  Color de dibujo (0-255): "; cin >> color;
                Mat3 M = makeTranslation(cx,cy) * makeRotation(angle) * makeTranslation(-cx,-cy);
                vector<Point2D> rotated(poly.size());
                for (int i = 0; i < (int)poly.size(); ++i)
                    rotated[i] = applyMat(M, poly[i]);
                drawPolygon(img, rotated, color);
                cout << "  Forma rotada y redibujada sobre la imagen.\n";
                showImage(img, "Rotacion de forma  " + to_string((int)angle) + " grados");
            }

        } else if (op == 3) {
            if (!ensureLoaded(img)) { cout << "\n"; continue; }
            double sx, sy;
            cout << "  Factores de escala (sx sy): "; cin >> sx >> sy;
            img = applyTransformToImage(img, makeScale(sx, sy));
            cout << "  Escala aplicada.\n";
            showImage(img, "Escala  sx=" + to_string(sx).substr(0,4)
                           + "  sy=" + to_string(sy).substr(0,4));

        } else {
            cout << "  [Error] Opcion invalida.\n";
        }
        cout << "\n";
    }
}

// ════════════════════════════════════════════════════════════
//  MODULO 6 — Procesamiento de Imagen
// ════════════════════════════════════════════════════════════
static void menuModulo6(Image& img) {
    for (;;) {
        printHeader("MODULO 6 — Procesamiento de Imagen");
        imgStatus(img);
        cout << "  [1]  Recortar ROI (bounding-box de un poligono)\n"
             << "  [2]  Transformar solo el interior del ROI\n"
             << "  [3]  Detectar figuras  (BFS + circularidad)\n"
             << "  [0]  <- Volver\n"
             << "  Opcion: ";
        int op; cin >> op;
        if (op == 0) break;

        if (op == 1) {
            if (!ensureLoaded(img)) { cout << "\n"; continue; }
            vector<Point2D> poly = readPolygon();
            if ((int)poly.size() < 3) { cout << "  [Error] Minimo 3 puntos.\n\n"; continue; }
            Image crop = cropROI(img, poly);
            if (crop.width > 0) {
                showImage(crop, "Recorte ROI  " + to_string(crop.width)
                                + "x" + to_string(crop.height) + "px");
                string fn; cout << "  Guardar recorte en archivo: "; cin >> fn;
                savePGM(crop, fn);
            }

        } else if (op == 2) {
            if (!ensureLoaded(img)) { cout << "\n"; continue; }
            vector<Point2D> poly = readPolygon();
            if ((int)poly.size() < 3) { cout << "  [Error] Minimo 3 puntos.\n\n"; continue; }
            Mat3 M = askTransformation();
            img = applyTransformToROI(img, poly, M);
            cout << "  Transformacion aplicada solo al ROI.\n";
            showImage(img, "Transformacion de ROI");

        } else if (op == 3) {
            if (!ensureLoaded(img)) { cout << "\n"; continue; }
            detectFigures(img);
            showFiguresOverlay(img);

        } else {
            cout << "  [Error] Opcion invalida.\n";
        }
        cout << "\n";
    }
}

// ════════════════════════════════════════════════════════════
//  MAIN — Menu principal por modulos
// ════════════════════════════════════════════════════════════
int main() {
    cout << "╔══════════════════════════════════════════╗\n"
         << "║   Procesador Geometrico de Imagenes      ║\n"
         << "║              C++17  —  from scratch      ║\n"
         << "╚══════════════════════════════════════════╝\n\n";

    // Ventana OpenCV persistente (solo para visualizacion)
    cv::namedWindow(WIN, cv::WINDOW_NORMAL);
    cv::resizeWindow(WIN, 600, 600);

    Image img;

    for (;;) {
        cout << "══════════════════════════════════════════\n"
             << "  MENU PRINCIPAL\n"
             << "══════════════════════════════════════════\n";
        imgStatus(img);
        cout << "  [I]  Imagen   — Cargar / Guardar / Previsualizar\n"
             << "  ──────────────────────────────────────\n"
             << "  [1]  Modulo 1 — Puntos y Vectores\n"
             << "  [2]  Modulo 2 — Lineas y Segmentos\n"
             << "  [3]  Modulo 3 — Poligonos\n"
             << "  [4]  Modulo 4 — Circulos y Elipses\n"
             << "  [5]  Modulo 5 — Transformaciones Geometricas\n"
             << "  [6]  Modulo 6 — Procesamiento de Imagen\n"
             << "  ──────────────────────────────────────\n"
             << "  [0]  Salir\n"
             << "══════════════════════════════════════════\n"
             << "  Opcion: ";

        string input; cin >> input;

        if      (input == "0")            { cout << "\n  Hasta luego.\n"; cv::destroyAllWindows(); break; }
        else if (input == "I" || input == "i") menuImagen(img);
        else if (input == "1")            menuModulo1();
        else if (input == "2")            menuModulo2(img);
        else if (input == "3")            menuModulo3(img);
        else if (input == "4")            menuModulo4(img);
        else if (input == "5")            menuModulo5(img);
        else if (input == "6")            menuModulo6(img);
        else cout << "  [Error] Opcion invalida. Escribe I, 1-6 o 0.\n";

        cout << "\n";
    }
    return 0;
}
