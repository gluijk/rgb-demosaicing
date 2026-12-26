# Digital camera RGB demosaicing algorithms
# www.overfitting.net
# https://www.overfitting.net/2026/12/comparando-algoritmos-de-demosaicing.html


library(tiff)


#################################
# 1. COMPILE C++ FUNCTIONS

library(Rcpp)

# NOTA: pack_rgb_array() está en un namespace anónimo (enlace interno)
# por lo que no hay colisión de símbolos entre unidades de traducción

# Algoritmos revisados (4)
sourceCpp("ahd_rggb.cpp")
sourceCpp("lmmse_rggb.cpp")
sourceCpp("markesteijn_xtrans.cpp")
sourceCpp("amaze_rggb.cpp")

# Algoritmos no revisados (4)
sourceCpp("ppg_rggb.cpp")
sourceCpp("vng_rggb.cpp")
sourceCpp("dcb_rggb.cpp")
sourceCpp("rcd_rggb.cpp")



#################################
# 2. R WRAPPERS

# Algoritmos revisados (4)
demosaic_ahd_rggb <- function(raw, clip = TRUE, linearize = FALSE) {
    if (!is.matrix(raw) || !is.numeric(raw)) {
        stop("`raw` debe ser una matriz numérica en patrón RGGB.")
    }
    if (!is.double(raw)) {
        storage.mode(raw) <- "double"
    }
    
    ahd_rggb_cpp(raw, clip = clip, linearize = linearize)
}

demosaic_lmmse_rggb <- function(raw, clip = TRUE, sigma = 0.05, linearize = FALSE) {
    if (!is.matrix(raw) || !is.numeric(raw)) {
        stop("`raw` debe ser una matriz numérica en patrón RGGB.")
    }
    if (!is.double(raw)) {
        storage.mode(raw) <- "double"
    }
    
    lmmse_rggb_cpp(raw, clip = clip, sigma = sigma, linearize = linearize)
}

demosaic_markesteijn_xtrans <- function(raw, passes = 3L, clip = TRUE, linearize = FALSE) {
    if (!is.matrix(raw) || !is.numeric(raw)) {
        stop("`raw` debe ser una matriz numérica en patrón X-Trans.")
    }
    if (!is.double(raw)) {
        storage.mode(raw) <- "double"
    }
    passes <- as.integer(passes)
    if (length(passes) != 1L || is.na(passes) || !(passes %in% c(1L, 3L))) {
        stop("`passes` debe ser 1 o 3.")
    }
    if (!is.logical(clip) || length(clip) != 1L || is.na(clip)) {
        stop("`clip` debe ser un valor lógico escalar (TRUE o FALSE).")
    }
    
    markesteijn_xtrans_cpp(raw = raw, passes = passes, clip = clip, linearize = linearize)    
}

demosaic_amaze_rggb <- function(raw, clip = TRUE, sigma = 0.05,
                                linearize = FALSE, init_gain = 1) {
    if (!is.matrix(raw) || !is.numeric(raw)) {
        stop("`raw` debe ser una matriz numérica en patrón RGGB.")
    }
    if (!is.double(raw)) {
        storage.mode(raw) <- "double"
    }
    
    amaze_rggb_cpp(raw, clip = clip, sigma = sigma,
                   linearize = linearize, init_gain = init_gain)
}


# Algoritmos no revisados (4)
demosaic_ppg_rggb <- function(raw) {
    if (!is.matrix(raw) || !is.numeric(raw)) {
        stop("`raw` debe ser una matriz numérica en patrón RGGB.")
    }
    if (!is.double(raw)) {
        storage.mode(raw) <- "double"
    }
    
    ppg_rggb_cpp(raw)
}

demosaic_vng_rggb <- function(raw) {
    if (!is.matrix(raw) || !is.numeric(raw)) {
        stop("`raw` debe ser una matriz numérica en patrón RGGB.")
    }
    if (!is.double(raw)) {
        storage.mode(raw) <- "double"
    }
    
    vng_rggb_cpp(raw)
}

demosaic_dcb_rggb <- function(raw, iterations = 2L) {
    if (!is.matrix(raw) || !is.numeric(raw)) {
        stop("`raw` debe ser una matriz numérica en patrón RGGB.")
    }
    if (!is.double(raw)) {
        storage.mode(raw) <- "double"
    }
    iterations <- as.integer(iterations)
    if (is.na(iterations) || iterations < 0L) {
        stop("`iterations` debe ser un entero >= 0.")
    }
    
    dcb_rggb_cpp(raw, iterations = iterations)
}

demosaic_rcd_rggb <- function(raw, linearize = FALSE) {
    if (!is.matrix(raw) || !is.numeric(raw)) {
        stop("`raw` debe ser una matriz numérica en patrón RGGB.")
    }
    if (!is.double(raw)) {
        storage.mode(raw) <- "double"
    }
    
    rcd_rggb_cpp(raw, linearize = linearize)
}



#################################
# 3. BUILD UNDEMOSAICED TEST IMAGE FROM RGB TEST IMAGE

# Leer RGB de prueba y muestrear patrones Bayer y X-Trans
rgb_test <- readTIFF("test.tif", native = FALSE)
if (!is.array(rgb_test) || length(dim(rgb_test)) != 3L || dim(rgb_test)[3] < 3L) {
    stop("`test.tif` debe contener una imagen RGB de 3 canales.")
}
rows <- dim(rgb_test)[1]
cols <- dim(rgb_test)[2]


# Bayer sensor
raw_rggb <- matrix(0.0, nrow = rows, ncol = cols)

# Paridad en base 1 de R:
# (impar, impar) -> R   | (impar, par) -> G
# (par, impar)   -> G   | (par, par)   -> B
r_odd  <- seq.int(1L, rows, by = 2L)
r_even <- seq.int(2L, rows, by = 2L)
c_odd  <- seq.int(1L, cols, by = 2L)
c_even <- seq.int(2L, cols, by = 2L)

if (length(r_odd) && length(c_odd)) {
    raw_rggb[r_odd, c_odd]   <- rgb_test[r_odd, c_odd, 1L]
}
if (length(r_odd) && length(c_even)) {
    raw_rggb[r_odd, c_even]  <- rgb_test[r_odd, c_even, 2L]
}
if (length(r_even) && length(c_odd)) {
    raw_rggb[r_even, c_odd]  <- rgb_test[r_even, c_odd, 2L]
}
if (length(r_even) && length(c_even)) {
    raw_rggb[r_even, c_even] <- rgb_test[r_even, c_even, 3L]
}

writeTIFF(raw_rggb, "test_rggb.tif", bits.per.sample = 16)
raw_rggb=readTIFF("test_rggb.tif")  # when already created



# X-Trans sensor
raw_xtrans <- matrix(0.0, nrow = rows, ncol = cols)

# Patrón X-Trans 6x6 canónico: (0=R, 1=G, 2=B), esquina (1,1) en base 1 -> G
xtrans_cfa_6x6 <- matrix(c(
    1L, 2L, 1L, 1L, 0L, 1L,
    0L, 1L, 0L, 2L, 1L, 2L,
    1L, 2L, 1L, 1L, 0L, 1L,
    1L, 0L, 1L, 1L, 2L, 1L,
    2L, 1L, 2L, 0L, 1L, 0L,
    1L, 0L, 1L, 1L, 2L, 1L
), nrow = 6L, ncol = 6L, byrow = TRUE)

rr <- ((seq_len(rows) - 1L) %% 6L) + 1L
cc <- ((seq_len(cols) - 1L) %% 6L) + 1L
cfa_mat <- xtrans_cfa_6x6[rr, cc, drop = FALSE]

idx_r <- which(cfa_mat == 0L, arr.ind = TRUE)
idx_g <- which(cfa_mat == 1L, arr.ind = TRUE)
idx_b <- which(cfa_mat == 2L, arr.ind = TRUE)

if (nrow(idx_r)) raw_xtrans[idx_r] <- rgb_test[cbind(idx_r, 1L)]
if (nrow(idx_g)) raw_xtrans[idx_g] <- rgb_test[cbind(idx_g, 2L)]
if (nrow(idx_b)) raw_xtrans[idx_b] <- rgb_test[cbind(idx_b, 3L)]

writeTIFF(raw_xtrans, "test_xtrans.tif", bits.per.sample = 16)
raw_xtrans=readTIFF("test_xtrans.tif")  # when already created



#################################
# 4. DEMOSAICING EXAMPLES

# Algoritmos revisados (4)
rgb_ahd <- demosaic_ahd_rggb(raw_rggb)
rgb_lmmse <- demosaic_lmmse_rggb(raw_rggb)
rgb_xt_mark_3pass <- demosaic_markesteijn_xtrans(raw_xtrans)
rgb_amaze <- demosaic_amaze_rggb(raw_rggb)

# Algoritmos no revisados (4)
rgb_ppg <- demosaic_ppg_rggb(raw_rggb)
rgb_vng <- demosaic_vng_rggb(raw_rggb)
rgb_dcb <- demosaic_dcb_rggb(raw_rggb)
rgb_rcd <- demosaic_rcd_rggb(raw_rggb)



# Algoritmos revisados (4)
writeTIFF(rgb_ahd, "rgb_ahd.tiff", bits.per.sample = 16)
writeTIFF(rgb_lmmse, "rgb_lmmse.tiff", bits.per.sample = 16)
writeTIFF(rgb_xt_mark_3pass, "rgb_xt_mark_3pass.tiff", bits.per.sample = 16)
writeTIFF(rgb_amaze, "rgb_amaze.tiff", bits.per.sample = 16)

# Algoritmos no revisados (4)
writeTIFF(rgb_ppg, "rgb_ppg.tiff", bits.per.sample = 16)
writeTIFF(rgb_vng, "rgb_vng.tiff", bits.per.sample = 16)
writeTIFF(rgb_dcb, "rgb_dcb.tiff", bits.per.sample = 16)
writeTIFF(rgb_rcd, "rgb_rcd.tiff", bits.per.sample = 16)



#################################
# 5. PSNR RANKING

# PSNR (Peak Signal-to-Noise Ratio, relación señal-ruido de pico) mide cuánto se parece
# una imagen reconstruida a la original, en decibelios (dB).
# 
# PSNR = 10 * log10(MAX^2 / MSE)
#     MSE: es el error cuadrático medio entre ambas imágenes, sobre todos los píxeles y canales
#     MAX: es el valor máximo posible: 1 en tus imágenes (255 en 8 bits)
# 
# PSNR = 10*log10(1/mean((rgb_amaze - rgb_test)^2)) = -10*log10(mean((rgb_amaze - rgb_test)^2))
#
# Más alto es mejor. Como guía orientativa en demosaicing, por debajo de 30 dB suele haber
# defectos visibles y por encima de 40 dB cuesta distinguirlos.
# 
# Su limitación es que promedia el error y no tiene en cuenta la percepción: un moiré muy visible
# pero localizado puede penalizar poco. Conviene acompañarlo de una inspección visual o de métricas
# como SSIM (estructura) o CIEDE2000 (diferencia de color).

psnr <- function(x, ref, borde = 10) {  # descartar un borde de 10 píxeles
    i <- (borde + 1):(nrow(ref) - borde)
    j <- (borde + 1):(ncol(ref) - borde)
    -10 * log10(mean((x[i, j, ] - ref[i, j, ])^2))
}

res <- list(
    AHD   = demosaic_ahd_rggb(raw_rggb),
    LMMSE = demosaic_lmmse_rggb(raw_rggb),
    Markesteijn = demosaic_markesteijn_xtrans(raw_xtrans),
    PPG   = demosaic_ppg_rggb(raw_rggb),
    VNG   = demosaic_vng_rggb(raw_rggb),
    DCB   = demosaic_dcb_rggb(raw_rggb),
    RCD   = demosaic_rcd_rggb(raw_rggb),
    AMaZE = demosaic_amaze_rggb(raw_rggb)
)

sapply(res, psnr, ref = rgb_test)
# AHD         LMMSE       Markesteijn PPG         VNG         DCB         RCD         AMaZE 
# 39.33520    43.38540    31.90091    21.86772    21.87997    33.58176    26.01704    29.58202 


# Rendimiento mitad izquierda (faro) vs derecha (torture test sintético)
m <- ncol(rgb_test) %/% 2
comp = sapply(res, function(x) c(
    izquierda = psnr(x[, 1:m, ], rgb_test[, 1:m, ]),
    derecha   = psnr(x[, -(1:m), ], rgb_test[, -(1:m), ]))
    )

comp
#           AHD      LMMSE    Markesteijn PPG      VNG      DCB      RCD      AMaZE
# izquierda 40.47793 40.95350 36.41805    33.25783 34.52763 36.54752 37.24249 39.81608
# derecha   32.52568 35.43667 27.50643    18.06873 18.06957 29.23862 21.87221 25.87832


psnr_tab <- rbind(
    Fotografia = comp[1,],
    Sintetico = comp[2,]
)
colnames(psnr_tab) <- c("AHD", "LMMSE", "Markesteijn", "PPG", "VNG", "DCB", "RCD", "AMaZE")


# Rank algorithms by photographic PSNR (descending)
orden <- order(psnr_tab["Fotografia", ], decreasing = TRUE)
datos <- psnr_tab[, orden]

fotografico <- datos["Fotografia", ]
sintetico   <- datos["Sintetico", ]

colores <- c("steelblue", "grey25")

op <- par(mfrow = c(1, 2), mar = c(7, 4.5, 4, 1))

# Photographic performance
bp <- barplot(fotografico, col = colores[1], border = NA,
              ylim = c(0, 50), las = 2,
              ylab = "PSNR (dB)", main = "Fotografía faro Kodak")

abline(h = seq(10, 50, 10), col = "grey85", lty = 3)
text(bp, fotografico, labels = sprintf("%.1f", fotografico),
     srt = 90, adj = -0.1, cex = 0.7, xpd = TRUE)

# Synthetic performance
bp <- barplot(sintetico, col = colores[2], border = NA,
              ylim = c(0, 50), las = 2,
              ylab = "PSNR (dB)", main = "Imagen sintética aliasing")

abline(h = seq(10, 50, 10), col = "grey85", lty = 3)
text(bp, sintetico, labels = sprintf("%.1f", sintetico),
     srt = 90, adj = -0.1, cex = 0.7, xpd = TRUE)

par(op)



#################################
# 6. LOCAL PSNR CALCULATION

BORDE <- 10

# Reference image
half_rgb_test <- rgb_test[
    (BORDE + 1):(nrow(rgb_test) - BORDE),
    (BORDE + 1):(ncol(rgb_test) %/% 2 - BORDE),]
writeTIFF(half_rgb_test, "half_rgb_test.tif")

# Algorithms
alg <- c("lmmse", "ahd", "amaze", "xt_mark_3pass")
name <- c("LMMSE", "AHD", "AMaZE", "Markesteijn")
par(mfrow = c(2, 2))
for (i in 1:length(alg)) {
    
    # Select and crop image
    rgb <- get(paste0("rgb_", alg[i]))  # VERY INTERESTING USAGE OF get()
    half_rgb <- rgb[
        (BORDE + 1):(nrow(rgb) - BORDE),
        (BORDE + 1):(ncol(rgb) %/% 2 - BORDE),]
    # Save cropped image
    writeTIFF(half_rgb, paste0("half_rgb_", alg[i], ".tif"))
    
    # Per-pixel PSNR
    per_pixel_psnr <- -10 * log10(
        (
            (half_rgb[,,1] - half_rgb_test[,,1])^2 +
            (half_rgb[,,2] - half_rgb_test[,,2])^2 +
            (half_rgb[,,3] - half_rgb_test[,,3])^2
        ) / 3
    )
    
    # Draw histograms
    # Son muy pocos píxeles los que tienen PSNR=Inf (valores RGB idénticos) y quedan descartados del histograma
    cat(name[i], "- Inf values (dropped from histogram):", sum(is.infinite(per_pixel_psnr)), "\n")
    hist(
        per_pixel_psnr[!is.infinite(per_pixel_psnr)],
        probability = TRUE,
        main = name[i],
        xlim = c(10, 80), ylim=c(0, 0.08),
        breaks = 4000,
        xlab = "Per-pixel PSNR (dB)"
    )
    abline(v=30, col='red')
    
    # Binary classification
    per_pixel_psnr <- ifelse(per_pixel_psnr < 30, 0, 1)  # Inf becomes 1
    # Save PSNR map
    writeTIFF(per_pixel_psnr, paste0("per_pixel_psnr_", alg[i], ".tif"))
}
par(mfrow = c(1, 1))
