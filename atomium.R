# Projective geometry exercise: focal length estimation + stereographic reprojection + orthographic
# viewpoint transformation
# www.overfitting.net
# https://www.overfitting.net/2026/08/ejercicio-de-geometria-proyectiva.html

library(Rcpp)
library(tiff)


classify_aspect_ratio <- function(ratio, tolerance = 0.05) {
    # Orientation invariant
    ratio_norm <- if (ratio < 1) 1 / ratio else ratio
    
    # Canonical aspect ratios
    targets <- c(
        "1:1"  = 1/1,
        "3:2"  = 3/2,
        "4:3"  = 4/3,
        "16:9" = 16/9
    )
    
    # Relative deviation
    rel_dev <- abs(ratio_norm - targets) / targets
    idx <- which.min(rel_dev)
    
    if (rel_dev[idx] < tolerance) {
        return(names(targets)[idx])
    } else {
        return("")
    }
}


# MAGIC ASPECT RATIO/FOCAL LENGTH FUNCTION

# Main code based on Stack Overflow Java code found here:
# https://stackoverflow.com/questions/38285229/calculating-aspect-ratio-of-perspective-transform-destination-image
# https://stackoverflow.com/questions/1194352/proportions-of-a-perspective-deformed-rectangle/1222855#1222855

# Which is the implementation of the paper equations (section 4) by Zhengyou Zhang:
# "Whiteboard It! Convert Whiteboard Content into an Electronic Document"

# This function analyzes a given trapezoid (originally a rectangle in the real world) found on an image to calculate:
#  o The aspect ratio of the dimensions of the real world rectangle
#  o The focal length (in FF mm) that was used to capture the image
#  o The FOV in the x,y,diagonal axes
get_aspectratio_focallength_FOV <- function(width, height, x, y) {
    # width and height are the dimensions of the image in pixels
    # x and y are vectors containing the coordinates of the four vertices of the trapezoid
    # expressed in top-left, bottom-left, bottom-right, top-right order
    
    require(png)
    
    # Obtain image format aspect ratio
    image_aspect_ratio = width / height
    aspect_ratio_label = classify_aspect_ratio(image_aspect_ratio)
    
    # Plot of trapezoid for checking
    img=matrix(0, ncol=width, nrow=height)
    draw_line <- function(M, x0, y0, x1, y1) {
        n <- max(abs(x1 - x0), abs(y1 - y0)) + 1
        xs <- round(seq(x0, x1, length.out = n))
        ys <- round(seq(y0, y1, length.out = n))
        M[cbind(ys, xs)] <- 1
        M
    }
    # 3-pixel width lines
    for (dx in c(-1,0,1)) {
        for (dy in c(-1,0,1)) {
            img=draw_line(img, x[1]+dx, y[1]+dy, x[2]+dx, y[2]+dy)
            img=draw_line(img, x[2]+dx, y[2]+dy, x[3]+dx, y[3]+dy)
            img=draw_line(img, x[3]+dx, y[3]+dy, x[4]+dx, y[4]+dy)
            img=draw_line(img, x[4]+dx, y[4]+dy, x[1]+dx, y[1]+dy)
        }
    }
    writePNG(img, "trapezoid.png")
    
    
    # Let m1x,m1y...m4x,m4y be the (x,y) pixel coordinates of the 4 corners of the detected quadrangle
    # i.e. (m1x, m1y) are the cordinates of the first corner, (m2x, m2y) of the second corner and so on
    # m1, m2, m3, m4 follow the order: top-left, top-right, bottom-left, bottom-right
    # Let u0, v0 be the pixel coordinates of the principal point of the image (optical axis)
    # which for a normal camera will be the centre of the image: i.e. u0=IMAGEWIDTH/2, v0 =IMAGEHEIGHT/2
    # This assumption does not hold if the image has been cropped asymmetrically or shifted
    
    # Transform the image so the principal point is at (0,0) which makes the following equations much easier
    # Image center (principal point assumption)
    u0 <- width / 2
    v0 <- height / 2
    
    # Shift coordinates
    # NOTE: m1, m2, m3, m4 follow the order: top-left, top-right, bottom-left, bottom-right
    # as in the original paper "Whiteboard scanning and image enhancement" by Zhengyou Zhang
    # but (x,y) follow top-left, bottom-left, bottom-right, top-right
    m1x <- x[1] - u0; m1y <- y[1] - v0  # top-left
    m3x <- x[2] - u0; m3y <- y[2] - v0  # bottom-left
    m4x <- x[3] - u0; m4y <- y[3] - v0  # bottom-right
    m2x <- x[4] - u0; m2y <- y[4] - v0  # top-right
    
    # Compute k2
    k2 <- ((m1y - m4y) * m3x - (m1x - m4x) * m3y + m1x * m4y - m1y * m4x) /
          ((m2y - m4y) * m3x - (m2x - m4x) * m3y + m2x * m4y - m2y * m4x)
    # Compute k3
    k3 <- ((m1y - m4y) * m2x - (m1x - m4x) * m2y + m1x * m4y - m1y * m4x) /
          ((m3y - m4y) * m2x - (m3x - m4x) * m2y + m3x * m4y - m3y * m4x)
    # Focal length in pixels
    focal_length_px_squared <- -((k3 * m3y - m1y) * (k2 * m2y - m1y) + (k3 * m3x - m1x) * (k2 * m2x - m1x)) /
                                ((k3 - 1) * (k2 - 1))
    focal_length_px <- sqrt(focal_length_px_squared)

    
    # Calculate aspect ratio W/H
    
    # If k2==1 AND k3==1 the focal length equation is not solvable 
    # but the focal length is not needed to calculate the aspect ratio in that case
    # k2 and k3 become 1 when the rectangle is not distorted by perspective
    # The projective formula becomes numerically unstable when (k2−1)*(k3−1) -> 0 (affine case)
    # Check if projection is affine

    # D <- (k2 - 1)*(k3 - 1)
    # if (abs(k2 - 1) < eps && abs(k3 - 1) < eps) {
    #     # Case 1: affine
    # } else if (abs(D) < eps) {
    #     # Case 2: single vanishing direction
    # } else {
    #     # Case 3: full projective
    # }
    # # Both k’s near 1 → only Euclidean aspect ratio valid.
    # # Exactly one near 1 → nothing metrically identifiable.
    # # Neither near 1 → full recovery possible.
    
    eps <- 1e-6    
    if (abs(k2 - 1) < eps && abs(k3 - 1) < eps) {
    #if (k2 == 1 && k3 == 1) {
        # -------------------------------
        # Affine / weak-perspective case
        # -------------------------------
        # Parallel lines are approximately parallel in image
        # Foreshortening negligible, no projective correction needed
        cat("WARNING: affine / weak-perspective so aspect ratio derived from Euclidean distances, unstable focal length/FOV\n")
        whRatio <- sqrt(
            ((m2y - m1y)^2 + (m2x - m1x)^2) /  # observed width  (squared Euclidean distance between points m1 and m2)
            ((m3y - m1y)^2 + (m3x - m1x)^2)    # observed height (squared Euclidean distance between points m1 and m3)
        )
        # Focal length and FOV values will turn to NaN's
    } else {
        # ---------------------------------------
        # Full projective perspective case
        # ---------------------------------------
        # Corrects trapezoidal distortion using k2, k3, and focal length
        # Computes metric length ratio under perspective projection
        whRatio <- sqrt(
            ((k2 - 1)^2 +
             (k2 * m2y - m1y)^2 / focal_length_px_squared +
             (k2 * m2x - m1x)^2 / focal_length_px_squared) /
            ((k3 - 1)^2 +
             (k3 * m3y - m1y)^2 / focal_length_px_squared +
             (k3 * m3x - m1x)^2 / focal_length_px_squared)
        )
    }
    
    # FOV calculations (radians)
    diag_px <- sqrt(width^2 + height^2) 
    FOV_x  <- 2 * atan((width  / 2) / focal_length_px)
    FOV_y  <- 2 * atan((height / 2) / focal_length_px)
    FOV_d  <- 2 * atan((diag_px / 2) / focal_length_px)
    
    rad2deg <- function(r) r * 180 / pi
    FOV_x_deg  <- rad2deg(FOV_x)
    FOV_y_deg  <- rad2deg(FOV_y)
    FOV_d_deg  <- rad2deg(FOV_d)
    
    # ---- FF equivalent focal length (mm) ----
    FF_diag_mm <- sqrt(36^2 + 24^2)  # FF sensor dimensions in mm (nominal FF sensor)
    # FF_diag_mm <- sqrt(35.8^2 + 23.9^2)  # FF sensor dimensions in mm (Sony A7 II)
    focal_length_FF_mm <- (FF_diag_mm / 2) / tan(FOV_d / 2)
    # focal_length_FF_mm = focal_length_px * FF_diag_mm / diag_px

    # ---- PRINT RESULTS ----
    cat(sprintf("Image aspect ratio (W/H): %.2f %s\n", image_aspect_ratio,
                ifelse(aspect_ratio_label=="", "", paste0("[",aspect_ratio_label,"]"))))
    cat(sprintf("Rectangle aspect ratio (W/H): %.2f\n", whRatio))
    cat(sprintf("Focal length FF: %.2fmm\n", focal_length_FF_mm))
    cat(sprintf("FOV X/Y/Diag: %.1f° / %.1f° / %.1f°\n", FOV_x_deg, FOV_y_deg, FOV_d_deg))

    return(list(
        image_aspect_ratio = image_aspect_ratio,
        rectangle_aspect_ratio = whRatio,
        # focal_length_pixels = focal_length_px,  # image dependant value, not relevant
        focal_length_FF_mm = focal_length_FF_mm,
        FOV_x_deg = FOV_x_deg,
        FOV_y_deg = FOV_y_deg,
        FOV_diag_deg = FOV_d_deg
    ))
}




# Calculo de la matriz de rotación para rectificar un trapezoide a rectángulo
# 
# H: alto de la imagen en píxeles
# W: ancho de la imagen en píxeles
# fl_FF_mm: distancia focal en equivalente FF (mm)
# pts: Matriz o data.frame 4x2 con las esquinas (X, Y) en píxeles
#      Orden: 1=Top-Left, 2=Bottom-Left, 3=Bottom-Right, 4=Top-Right
#      Criterio: el píxel superior izquierdo de la imagen se indexa como (1,1)
#                creciendo la coordenada X hacia la derecha y la coordenada Y hacia abajo
get_rectifying_rotation <- function(H, W, fl_FF_mm, pts) {
    
    # Cómo el cuadrilátero de salida aparece alineado con los ejes X e Y:
    # desaparecen los puntos de fuga (las rectas paralelas vuelven a ser paralelas)
    # las dos familias de rectas del rectángulo recuperan la perpendicularidad
    # (gracias a la ortogonalización de d1 y d2) y como elegimos que esas dos direcciones
    # definan los ejes X e Y de la cámara virtual, el cuadrilátero se convierte en
    # un rectángulo alineado con los ejes horizontal y vertical de la imagen
    
    # 1. Parámetros de cámara
    diag_mm <- sqrt(36.0^2 + 24.0^2)
    diag_pixel <- sqrt(H^2 + W^2)
    f_pixel <- fl_FF_mm * (diag_pixel / diag_mm)
    
    # Centro óptico adaptado para indexación en base 1
    cx <- (W + 1.0) / 2.0
    cy <- (H + 1.0) / 2.0
    
    K_inv <- matrix(c(
        1/f_pixel, 0,         -cx/f_pixel,
        0,         1/f_pixel, -cy/f_pixel,
        0,         0,         1
    ), nrow=3, byrow=TRUE)
    
    # 2. Funciones auxiliares
    cross_prod <- function(a, b) {
        c(a[2]*b[3] - a[3]*b[2],
          a[3]*b[1] - a[1]*b[3],
          a[1]*b[2] - a[2]*b[1])
    }
    normalize <- function(v) { v / sqrt(sum(v^2)) }
    
    # Convertir puntos a coordenadas homogéneas
    P <- cbind(as.matrix(pts), 1)
    
    # 3. Calcular puntos de fuga (ORDEN: TL, BL, BR, TR)
    # Horizontal (eje X): Intersección de la línea superior (TL-TR) y la inferior (BL-BR)
    l_top <- cross_prod(P[1,], P[4,])
    l_bot <- cross_prod(P[2,], P[3,])
    v1_homo <- cross_prod(l_top, l_bot) 
    
    # Vertical (eje Y): Intersección de la línea izquierda (TL-BL) y la derecha (TR-BR)
    l_left <- cross_prod(P[1,], P[2,])
    l_right <- cross_prod(P[4,], P[3,])
    v2_homo <- cross_prod(l_left, l_right) 
    
    # 4. De-proyectar a rayos 3D
    d1 <- normalize(as.vector(K_inv %*% v1_homo))
    d2 <- normalize(as.vector(K_inv %*% v2_homo))
    
    # 5. Corrección de signos (orientación de cámara)
    if (d1[1] < 0) d1 <- -d1
    if (d2[2] < 0) d2 <- -d2
    
    # 6. Forzar ortogonalidad (Gram-Schmidt)
    d2_ortho <- d2 - sum(d1 * d2) * d1
    d2_ortho <- normalize(d2_ortho)
    
    # 7. Eje Z (Normal al plano)
    d3 <- cross_prod(d1, d2_ortho)
    d3 <- normalize(d3)
    
    # 8. Matriz de rotación final
    return(matrix(c(d1, d2_ortho, d3), nrow=3, byrow=TRUE))
}



###################################################
# 1. FOCAL LENGTH ESTIMATION

# The estimated focal length will be used to perform the next step (stereograpic reprojection)

# Trapezoid coordinates on the Atomium (Brussels)
width=1440; height=1913
x=c(152,  498, 1069, 977)  # top-left, bottom-left, bottom-right, top-right
y=c(434, 1509, 1097, 530)
AR=get_aspectratio_focallength_FOV(width, height, x, y)

fl_FF_mm=AR$focal_length_FF_mm  # 12.28mm to be used in the next step


###################################################
# 2. STEREOGRAPHIC REPROJECTION

# With the stereographic reprojection ellipses will become circles and their centre will correspond
# to the spheres centre projection needed the next step (orthographic viewpoint transformation)

# Compile reprojection functions
sourceCpp("linear2stereographic.cpp")  # preserves radial lines, conformal vs 3D sphere, restores spheres as circles
sourceCpp("stereographic2linear.cpp")

img=readTIFF("atomium.tif")
stereographic <- linear_to_stereographic_rcpp(img, fl_FF_mm = fl_FF_mm)
writeTIFF(stereographic, "atomium_stereographic.tif")

# Now we draw the circles and their centres and save it again to bring it back to pinhole
img=readTIFF("atomium_stereographic_circles.tif")
linear <- stereographic_to_linear_rcpp(img, fl_FF_mm = fl_FF_mm)
writeTIFF(linear, "atomium_back2linear.tif")


###################################################
# 3. ORTHOGRAPHIC VIEWPOINT TRANSFORMATION

# Now we will obtain the orthographic projection using the centre of the 4 spheres as a reference

# Compile camera rotation function
sourceCpp("camera_rotation.cpp")

img <- readTIFF("atomium.tif")  # read linear image again
img <- readTIFF("atomium_back2linear.tif")  # read linear image again

# Reading the centre of the 4 reference spheres 
esquinas <- matrix(c(
    330,  492,   # p1: TL
    591,  1409,  # p2: BL
    1052, 1090,  # p3: BR
    960,  548    # p4: TR
), ncol=2, byrow=TRUE)

# Obtener matriz rotación rectificadora
R_frontal <- get_rectifying_rotation(H = nrow(img), W = ncol(img), fl_FF_mm = fl_FF_mm, pts = esquinas)
img_frontal <- rotate_camera_rcpp(img, R_frontal, fl_FF_mm = fl_FF_mm,
                                  zoom = 0.8, shift_x = -550)
writeTIFF(img_frontal, "atomium_frontal.tif")
writeTIFF(img_frontal, "atomium_frontal_circles.tif")
