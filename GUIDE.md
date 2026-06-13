# SU Seislet Transform — Complete Guide
**Seislet Transform for Ground-Roll Reduction using Plane-Wave Destruction**

---

## 1. Complete File List

| File | Role | Status |
|------|------|--------|
| `suutils.h / .c` | Shared utilities (`adjnull`, `SF_NINT`) | ✅ Complete |
| `suband.h / .c` | Banded matrix solver | ✅ Complete |
| `apfilt.h / .c` | All-pass filter coefficients (core math) | ✅ Complete |
| `pwd.h / .c` | Plane-wave filter matrix | ✅ Complete |
| `predict.h / .c` | Trace prediction engine | ✅ Complete |
| `seislet.h / .c` | Seislet lifting-scheme transform | ✅ Complete |
| `allp2.h / .c` | 2-D plane-wave destruction filter | ✅ Complete |
| `sudivutil.h / .c` | Triangle smoother + CGLS solver | ✅ Complete |
| `div2.h / .c` | 2-D smooth division | ✅ Complete |
| `dip2.h / .c` | 2-D dip estimation | ✅ Complete |
| `threshold.h / .c` | IQR amplitude thresholding | ✅ Complete |
| `suthreshold.c` | **SU program**: threshold coefficients | ✅ **READY** |
| `suseislet.c` | **SU program**: forward/inverse seislet | ✅ **READY** |
| `sudip.c` | **SU program**: dip estimation | ✅ **READY** |
| `Makefile` | Build system | ✅ Complete |

---

## 2. Folder Structure

Put ALL files in one folder:

```
/home/vandanu/programs/SeisUnix/src/SeisSU/
├── Makefile
├── suutils.h        suutils.c
├── suband.h         suband.c
├── apfilt.h         apfilt.c
├── pwd.h            pwd.c
├── predict.h        predict.c
├── seislet.h        seislet.c
├── allp2.h          allp2.c
├── sudivutil.h      sudivutil.c
├── div2.h           div2.c
├── dip2.h           dip2.c
├── threshold.h      threshold.c
├── suthreshold.c
├── suseislet.c
└── sudip.c
```

---

## 3. Step-by-Step Compilation

Open a terminal and run these commands **in order**:

### Step 1 — Create the folder
```bash
mkdir -p /home/vandanu/programs/SeisUnix/src/SeisSU
```

### Step 2 — Copy all files into it
```bash
# (copy all .c, .h, and Makefile files you downloaded here)
cp *.c *.h Makefile /home/vandanu/programs/SeisUnix/src/SeisSU/
```

### Step 3 — Compile
```bash
cd /home/vandanu/programs/SeisUnix/src/SeisSU
make
```
You should see:
```
>>> Built: suthreshold
>>> Built: suseislet
>>> Built: sudip
```

### Step 4 — Install
```bash
make install
```
This copies the 3 programs into `/home/vandanu/programs/SeisUnix/bin/`
so they are available anywhere in the terminal.

### Step 5 — Verify
```bash
suthreshold --help
suseislet   --help
sudip       --help
```
Each prints its usage documentation.

---

## 4. What the Compile Command Means (for beginners)

When you type `make`, it runs:

```bash
# Step A: compile each .c file into an object .o file
#   -O2     = optimise (faster program)
#   -Wall   = show all warnings
#   -I.     = look for .h files in the current folder
#   -I...   = look for su.h, segy.h in SU's include folder
gcc -O2 -Wall -I/home/vandanu/.../include -I. -c dip2.c -o dip2.o

# Step B: link all .o files into a single executable
#   libsu.a  = SU functions  (gettr, puttr, ealloc, err, warn ...)
#   libpar.a = parameter reading (getparint, getparfloat ...)
#   libcwp.a = CWP math utilities
#   -lm      = standard C math (sqrtf, fabsf, expf ...)
gcc -o sudip sudip.o dip2.o allp2.o div2.o sudivutil.o apfilt.o suutils.o \
    .../libsu.a .../libpar.a .../libcwp.a -lm
```

---

## 5. How Each Program Is Used

### sudip — Estimate the dip field

```bash
sudip n2=64 rect1=5 rect2=5 niter=5 verb=1 < shot.su > dip.su
```

| Parameter | Default | Meaning |
|-----------|---------|---------|
| `n2=` | required | Number of traces (must match your data) |
| `niter=5` | 5 | Outer dip-update iterations (more = more accurate) |
| `liter=20` | 20 | Inner CG smoothing iterations |
| `nw=1` | 1 | Filter order (1 = Haar-like, 2 = more accurate) |
| `rect1=5` | 5 | Smoothing radius along time (samples) |
| `rect2=5` | 5 | Smoothing radius along traces |
| `p0=0` | 0 | Initial dip estimate |
| `sign=0` | 0 | 0 = additive update, 1 = multiplicative |
| `verb=0` | 0 | 1 = print convergence info |

---

### suseislet — Forward or inverse seislet transform

```bash
# Forward (data → seislet coefficients):
suseislet n2=64 dip=dip.su type=b < shot.su > seislet.su

# Inverse (seislet coefficients → data):
suseislet n2=64 dip=dip.su type=b inv=1 < thresh.su > clean.su
```

| Parameter | Default | Meaning |
|-----------|---------|---------|
| `n2=` | required | Number of traces (**must be a power of 2**: 32, 64, 128…) |
| `dip=` | required | SU dip file from sudip |
| `inv=0` | 0 | 0 = forward, 1 = inverse |
| `type=b` | b | Wavelet: `b`=biorthogonal, `l`=linear, `h`=Haar |
| `eps=0.01` | 0.01 | Regularization (larger = smoother prediction) |
| `order=1` | 1 | All-pass filter order |
| `unit=0` | 0 | 1 = apply orthonormal scaling |

---

### suthreshold — Threshold seislet coefficients

```bash
suthreshold scale=1.5 < seislet.su > thresh.su
```

| Parameter | Default | Meaning |
|-----------|---------|---------|
| `scale=1.5` | 1.5 | IQR multiplier. Samples outside `[Q1 - s*(Q3-Q1), Q3 + s*(Q3-Q1)]` are zeroed. Smaller = more aggressive |

---

## 6. Full Ground-Roll Removal Workflow

```bash
# Your input shot gather:  shot.su
# Number of traces:        n2=64  (must be a power of 2)

# ── Step 1: Estimate dip ──────────────────────────────────────────
sudip n2=64 rect1=5 rect2=5 niter=5 verb=1 < shot.su > dip.su

# ── Step 2: Forward seislet transform ────────────────────────────
suseislet n2=64 dip=dip.su type=b eps=0.01 < shot.su > seislet.su

# ── Step 3: Threshold (suppresses ground roll) ────────────────────
#   Ground roll concentrates in the detail coefficients.
#   Start with scale=1.5 and adjust for your data.
suthreshold scale=1.5 < seislet.su > thresh.su

# ── Step 4: Inverse seislet transform ────────────────────────────
suseislet n2=64 dip=dip.su type=b eps=0.01 inv=1 < thresh.su > clean.su

# ── Step 5: View and compare ─────────────────────────────────────
suximage < shot.su  title="Original"   &
suximage < clean.su title="After seislet ground-roll removal"
```

---

## 7. Quick Test (no real data needed)

Run this to verify the programs work after installation:

```bash
# Create a 64-trace, 512-sample synthetic dataset
sunull nt=512 ntr=64 dt=0.002 | sugain scale=1.0 > test.su

# Estimate dip on the synthetic (will be near zero)
sudip n2=64 < test.su > test_dip.su

# Forward seislet
suseislet n2=64 dip=test_dip.su type=h < test.su > test_fwd.su

# Inverse seislet (should reconstruct the original)
suseislet n2=64 dip=test_dip.su type=h inv=1 < test_fwd.su > test_inv.su

# Compute reconstruction error (should be near zero)
suop2 test.su test_inv.su op=diff | sumax
```

---

## 8. Troubleshooting

### `make` says "cannot find su.h"
```bash
# Check that SU headers exist:
ls /home/vandanu/programs/SeisUnix/include/su.h
# If missing, SU itself needs to be (re)compiled first.
```

### `make` says "cannot find libsu.a"
```bash
ls /home/vandanu/programs/SeisUnix/lib/libsu.a
# If missing, go to $CWPROOT and run: make && make install
```

### `suseislet` says "n2 must be a power of 2"
The seislet transform requires exactly n2 = 2^k traces.
Use `suwind` to pick a power-of-2 count:
```bash
suwind < data.su key=tracl min=1 max=64 > data64.su
```

### `sudip` gives strange dip values
- Increase `rect1` and `rect2` for more smoothing
- Try `niter=10` for more iterations
- Check that `n2` matches the actual number of traces in your data:
  ```bash
  suinfo < data.su | grep traces
  ```

### Reconstruction error is large
For the best forward/inverse reconstruction, use `type=h` (Haar).
`type=b` (biorthogonal) is better for ground-roll removal but its
adjoint is not the exact inverse — this is expected and normal.

---

## 9. How It All Fits Together (for your thesis)

```
shot.su
   │
   ▼
[sudip]  ←── plane-wave destruction PWD
   │          allp2.c → apfilt.c
   │          div2.c  → sudivutil.c (triangle smoother + CGLS)
   │
   ▼ dip.su
   │
   ▼
[suseislet --forward]  ←── lifting scheme
   │                        seislet.c → predict.c → pwd.c → apfilt.c
   │                                             └→ suband.c
   ▼ seislet.su
   │
   ▼
[suthreshold]  ←── IQR thresholding  (threshold.c)
   │
   ▼ thresh.su
   │
   ▼
[suseislet --inverse]  ←── same lifting, reversed
   │
   ▼
clean.su  (ground roll suppressed)
```
