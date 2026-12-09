"""
GPU renderer for the 3D view (OpenGL 3.3, off-screen): per-pixel lighting, multisampling, glossy
GaussView-like atoms, smooth VMD-like isosurfaces, real transparency with depth (atoms stay visible
inside translucent orbitals), black outlines, depth cueing.

The image is drawn into the normal QPainter view, which keeps labels, selections and editing as they
are. If OpenGL is not available, `Renderer.get()` returns None and the classic QPainter drawing is used.
"""
from __future__ import annotations

import os

import numpy as np
from PySide6.QtGui import QMatrix4x4, QOffscreenSurface, QOpenGLContext, QSurfaceFormat, QVector3D, QVector4D

GL_FLOAT, GL_TRIANGLES = 0x1406, 0x0004
GL_DEPTH_TEST, GL_CULL_FACE, GL_BLEND, GL_MULTISAMPLE = 0x0B71, 0x0B44, 0x0BE2, 0x809D
GL_FRONT, GL_BACK = 0x0404, 0x0405
GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA, GL_ONE = 0x0302, 0x0303, 1
GL_COLOR_BUFFER_BIT, GL_DEPTH_BUFFER_BIT = 0x4000, 0x0100
GL_MAX_RENDERBUFFER_SIZE, GL_MAX_SAMPLES = 0x84E8, 0x8D57

VERT = """#version 330 core
layout(location=0) in vec3 pos;
layout(location=1) in vec3 nrm;
layout(location=2) in vec4 col;
uniform mat4 mvp;
uniform mat4 view;
uniform float inflate;
out vec3 vN;
out vec4 vC;
out float vZ;
void main() {
    vec3 p = pos + nrm * inflate;
    vec4 vp = view * vec4(p, 1.0);
    vZ = vp.z;
    vN = mat3(view) * nrm;
    vC = col;
    gl_Position = mvp * vec4(p, 1.0);
}
"""

FRAG = """#version 330 core
in vec3 vN;
in vec4 vC;
in float vZ;
uniform vec3 L1;
uniform vec3 L2;
uniform float amb;
uniform float dif;
uniform float fill;
uniform float spec;
uniform float shin;
uniform int flatMode;
uniform vec4 flatColor;
uniform float fogOn;
uniform float zNear;
uniform float zFar;
uniform vec3 bg;
uniform float twoSided;
uniform float alphaMul;
out vec4 frag;
void main() {
    if (flatMode == 1) { frag = flatColor; return; }
    vec3 N = normalize(vN);
    if (twoSided > 0.5 && N.z < 0.0) N = -N;
    vec3 V = vec3(0.0, 0.0, 1.0);
    float d1 = max(dot(N, L1), 0.0);
    float d2 = max(dot(N, L2), 0.0);
    vec3 H = normalize(L1 + V);
    float s = pow(max(dot(N, H), 0.0), shin);
    float rim = pow(1.0 - max(N.z, 0.0), 3.0) * 0.12;
    vec3 c = vC.rgb * (amb + dif * d1 + fill * d2) + spec * s * vec3(1.0) + rim * vC.rgb;
    if (fogOn > 0.5) {
        float t = clamp((zFar - vZ) / max(zFar - zNear, 1e-3), 0.0, 1.0);
        c = mix(c, bg, 0.5 * t);
    }
    frag = vec4(c, vC.a * alphaMul);
}
"""


# --------------------------------------------------------------------------------------
# meshes (numpy, triangle soups)
# --------------------------------------------------------------------------------------
def icosphere(level):
    t = (1 + 5 ** 0.5) / 2
    v = [(-1, t, 0), (1, t, 0), (-1, -t, 0), (1, -t, 0), (0, -1, t), (0, 1, t), (0, -1, -t), (0, 1, -t),
         (t, 0, -1), (t, 0, 1), (-t, 0, -1), (-t, 0, 1)]
    f = [(0, 11, 5), (0, 5, 1), (0, 1, 7), (0, 7, 10), (0, 10, 11), (1, 5, 9), (5, 11, 4), (11, 10, 2),
         (10, 7, 6), (7, 1, 8), (3, 9, 4), (3, 4, 2), (3, 2, 6), (3, 6, 8), (3, 8, 9), (4, 9, 5), (2, 4, 11),
         (6, 2, 10), (8, 6, 7), (9, 8, 1)]
    verts = [np.array(p, float) / np.linalg.norm(p) for p in v]
    cache = {}

    def mid(a, b):
        k = (min(a, b), max(a, b))
        if k not in cache:
            m = verts[a] + verts[b]
            verts.append(m / np.linalg.norm(m))
            cache[k] = len(verts) - 1
        return cache[k]

    for _ in range(level):
        nf = []
        for a, b, c in f:
            ab, bc, ca = mid(a, b), mid(b, c), mid(c, a)
            nf += [(a, ab, ca), (b, bc, ab), (c, ca, bc), (ab, bc, ca)]
        f = nf
    V = np.array(verts)
    return V[np.array(f)]                         # (T, 3, 3) – positions = normals


SPHERES = {}


def unit_sphere(level):
    if level not in SPHERES:
        SPHERES[level] = icosphere(level)
    return SPHERES[level]


def unit_cylinder(n):
    a = np.linspace(0, 2 * np.pi, n + 1)[:-1]
    c, s = np.cos(a), np.sin(a)
    c1, s1 = np.roll(c, -1), np.roll(s, -1)
    p0 = np.stack([c, s, np.zeros(n)], 1)
    p1 = np.stack([c1, s1, np.zeros(n)], 1)
    q0 = np.stack([c, s, np.ones(n)], 1)
    q1 = np.stack([c1, s1, np.ones(n)], 1)
    tri = np.concatenate([np.stack([p0, p1, q1], 1), np.stack([p0, q1, q0], 1)])
    nrm = tri.copy()
    nrm[:, :, 2] = 0
    return tri, nrm


def sphere_mesh(centers, radii, colors, level):
    U = unit_sphere(level)                                     # (t, 3, 3)
    P = centers[:, None, None, :] + radii[:, None, None, None] * U[None]
    N = np.broadcast_to(U[None], P.shape)
    C = np.broadcast_to(colors[:, None, None, :], P.shape[:3] + (4,))
    return P.reshape(-1, 3, 3), N.reshape(-1, 3, 3), C.reshape(-1, 3, 4)


def cylinder_mesh(p0, p1, radii, colors, nseg):
    """Cylinders p0 → p1 (open, no caps)."""
    if not len(p0):
        return np.zeros((0, 3, 3)), np.zeros((0, 3, 3)), np.zeros((0, 3, 4))
    tri, nrm = unit_cylinder(nseg)
    d = p1 - p0
    L = np.linalg.norm(d, axis=1)
    w = d / np.maximum(L, 1e-9)[:, None]
    ref = np.where(np.abs(w[:, 2:3]) < 0.9, np.array([[0, 0, 1.0]]), np.array([[1.0, 0, 0]]))
    u = np.cross(w, ref)
    u /= np.linalg.norm(u, axis=1)[:, None]
    v = np.cross(w, u)
    B = np.stack([u * radii[:, None], v * radii[:, None], w * L[:, None]], axis=1)      # (m, 3, 3)
    Bn = np.stack([u, v, w], axis=1)
    P = np.einsum("tvk,mkj->mtvj", tri, B) + p0[:, None, None, :]
    N = np.einsum("tvk,mkj->mtvj", nrm, Bn)
    C = np.broadcast_to(colors[:, None, None, :], P.shape[:3] + (4,))
    return P.reshape(-1, 3, 3), N.reshape(-1, 3, 3), C.reshape(-1, 3, 4)


def interleave(P, N, C):
    out = np.empty((P.shape[0] * 3, 10), np.float32)
    out[:, 0:3] = P.reshape(-1, 3)
    out[:, 3:6] = N.reshape(-1, 3)
    out[:, 6:10] = C.reshape(-1, 4)
    return out


# --------------------------------------------------------------------------------------
def _u(p, name, value):
    """Set a uniform by name (PySide's number overloads need locations)."""
    loc = p.uniformLocation(name)
    if loc < 0:
        return
    if isinstance(value, bool):
        p.setUniformValue1i(loc, int(value))
    elif isinstance(value, int):
        p.setUniformValue1i(loc, value)
    elif isinstance(value, float):
        p.setUniformValue1f(loc, value)
    else:
        p.setUniformValue(loc, value)


class Renderer:
    _inst = None
    _failed = False

    @classmethod
    def get(cls):
        if cls._inst is None and not cls._failed and not os.environ.get("MOL3D_NO_GPU"):
            try:
                cls._inst = Renderer()
            except Exception as ex:  # noqa: BLE001
                cls._failed = True
                cls.error = str(ex)
        return cls._inst

    def __init__(self):
        from PySide6.QtOpenGL import QOpenGLShader, QOpenGLShaderProgram, QOpenGLVertexArrayObject
        fmt = QSurfaceFormat()
        fmt.setVersion(3, 3)
        fmt.setProfile(QSurfaceFormat.CoreProfile)
        self.ctx = QOpenGLContext()
        self.ctx.setFormat(fmt)
        if not self.ctx.create():
            raise RuntimeError("OpenGL context could not be created")
        self.surf = QOffscreenSurface()
        self.surf.setFormat(self.ctx.format())
        self.surf.create()
        if not self.ctx.makeCurrent(self.surf):
            raise RuntimeError("OpenGL context could not be made current")
        fv = self.ctx.format()
        if (fv.majorVersion(), fv.minorVersion()) < (3, 3):
            raise RuntimeError(f"OpenGL {fv.majorVersion()}.{fv.minorVersion()} – 3.3 needed")
        self.f = self.ctx.functions()
        self.prog = QOpenGLShaderProgram()
        ok = self.prog.addShaderFromSourceCode(QOpenGLShader.Vertex, VERT) and \
            self.prog.addShaderFromSourceCode(QOpenGLShader.Fragment, FRAG) and self.prog.link()
        if not ok:
            raise RuntimeError("shader: " + self.prog.log())
        self.vao = QOpenGLVertexArrayObject()
        self.vao.create()
        self.max_size = 8192
        try:
            self.max_size = int(self.f.glGetIntegerv(GL_MAX_RENDERBUFFER_SIZE)) or 8192
        except Exception:  # noqa: BLE001
            pass
        self.samples = 8
        self.renderer = str(self.f.glGetString(0x1F01))
        self._fbo = {}
        self._buf = {}
        self._sig = {}
        self._keep = {}
        self._geom_key = None
        self._geom = None
        self.ctx.doneCurrent()

    # ------------------------------------------------------------------ buffers
    def _buffer(self, key, data):
        from PySide6.QtOpenGL import QOpenGLBuffer
        b = self._buf.get(key)
        if b is None:
            b = QOpenGLBuffer(QOpenGLBuffer.VertexBuffer)
            b.create()
            b.setUsagePattern(QOpenGLBuffer.DynamicDraw)
            self._buf[key] = b
        b.bind()
        # upload only when the data changed (the cached scene stays on the GPU while rotating)
        sig = (id(data), data.shape, data.__array_interface__["data"][0])
        if self._sig.get(key) != sig or key == "trans":
            raw = data.tobytes()
            b.allocate(raw, len(raw))
            self._sig[key] = sig
            self._keep[key] = data                 # keep the array alive so its id is not reused
        return b

    def _draw(self, key, data):
        if data is None or not len(data):
            return
        b = self._buffer(key, data)
        p = self.prog
        stride = 40
        p.enableAttributeArray(0)
        p.enableAttributeArray(1)
        p.enableAttributeArray(2)
        p.setAttributeBuffer(0, GL_FLOAT, 0, 3, stride)
        p.setAttributeBuffer(1, GL_FLOAT, 12, 3, stride)
        p.setAttributeBuffer(2, GL_FLOAT, 24, 4, stride)
        self.f.glDrawArrays(GL_TRIANGLES, 0, len(data))
        b.release()

    def _fbos(self, w, h):
        from PySide6.QtOpenGL import QOpenGLFramebufferObject, QOpenGLFramebufferObjectFormat
        key = (w, h)
        if key not in self._fbo:
            if len(self._fbo) > 3:
                self._fbo.clear()
            ff = QOpenGLFramebufferObjectFormat()
            ff.setAttachment(QOpenGLFramebufferObject.Depth)
            ff.setSamples(self.samples)
            ms = QOpenGLFramebufferObject(w, h, ff)
            rf = QOpenGLFramebufferObjectFormat()
            res = QOpenGLFramebufferObject(w, h, rf)
            self._fbo[key] = (ms, res)
        return self._fbo[key]

    # ------------------------------------------------------------------ scene
    def scene(self, view, quality="normal"):
        """Opaque geometry (atoms + bonds) of a MolView, cached while nothing changes."""
        from PySide6.QtGui import QColor
        from rdkit import Chem
        from .app import PT, color_of
        mol = view.mol
        pos = view.positions()
        n = len(pos)
        style = view.style
        key = (id(mol), mol.GetNumAtoms(), view.conf_id, pos.tobytes(), style, view.show_h, quality,
               getattr(view, "disp_version", 0), _look_key(view),
               repr(sorted((k, c.rgb()) for k, c in view.atom_colors.items())),
               None if view.bond_colors is None else repr(sorted((k, c.rgb()) for k, c in view.bond_colors.items())))
        if key == self._geom_key:
            return self._geom
        syms = [a.GetSymbol() for a in mol.GetAtoms()]
        vis = np.array([view.visible(i) for i in range(n)], bool)
        strain = view.bond_colors is not None

        def rgba(c, a=1.0):
            return np.array([c.redF(), c.greenF(), c.blueF(), a], np.float32)

        ecol = getattr(view, "elem_color", color_of)
        acol = np.array([rgba(view.atom_colors.get(i) or ecol(s)) for i, s in enumerate(syms)])
        lk = getattr(view, "look", None) or {}
        single = None
        if lk.get("bond_mode") == "single":
            single = rgba(QColor(lk.get("bond_color", "#8c8c91")))
        if strain:
            acol = np.array([rgba(QColor(245, 245, 245) if s == "H" else QColor(185, 188, 195)) for s in syms])
        stick = (0.13 if style == "Ball & Stick" else 0.14) * float(lk.get("bond_scale", 1.0))
        if style == "Wireframe":
            stick = 0.035
        rad = np.array([view.atom_radius(s) for s in syms], float)
        if style == "Sticks" or style == "Wireframe":
            rad = np.full(n, stick)
        if strain:
            rad = np.minimum(rad, 0.16)
        if style == "Space filling":
            rad = np.array([PT.GetRvdw(s) * float(lk.get("atom_scale", 1.0)) if s != "*" else 0.18
                            for s in syms], float)
        level = {"draft": 2, "normal": 3, "high": 4}[quality]
        if n > 300:
            level = min(level, 2)
        nseg = {"draft": 12, "normal": 20, "high": 32}[quality]
        parts = []
        idx = np.nonzero(vis)[0]
        if len(idx):
            parts.append(sphere_mesh(pos[idx], rad[idx], acol[idx], level))
        if style != "Space filling":
            p0, p1, rr, cc = [], [], [], []
            disp = view.disp
            for b in disp.GetBonds():
                i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
                if not (vis[i] and vis[j]):
                    continue
                order = {Chem.BondType.DOUBLE: 2, Chem.BondType.TRIPLE: 3}.get(b.GetBondType(), 1)
                if strain or style == "Wireframe" or not lk.get("orders", True):
                    order = 1
                mid = (pos[i] + pos[j]) / 2
                if order == 1:
                    offs, r = [np.zeros(3)], stick
                else:
                    off = _plane_offset(disp, pos, i, j)
                    gap = 0.11 if order == 2 else 0.14
                    offs = [off * gap, -off * gap] if order == 2 else [off * gap, np.zeros(3), -off * gap]
                    r = stick * (0.62 if order == 2 else 0.5)
                for o in offs:
                    for a, e in ((i, mid), (j, mid)):
                        p0.append(pos[a] + o)
                        p1.append(e + o)
                        rr.append(r)
                        if strain:
                            bc = view.bond_colors.get((min(i, j), max(i, j)))
                            cc.append(rgba(bc) if bc is not None else rgba(QColor(150, 150, 155)))
                        elif single is not None:
                            cc.append(single)
                        else:
                            cc.append(acol[a])
            if p0:
                parts.append(cylinder_mesh(np.array(p0), np.array(p1), np.array(rr), np.array(cc), nseg))
        P = np.concatenate([x[0] for x in parts]) if parts else np.zeros((0, 3, 3))
        N = np.concatenate([x[1] for x in parts]) if parts else np.zeros((0, 3, 3))
        C = np.concatenate([x[2] for x in parts]) if parts else np.zeros((0, 3, 4))
        self._geom = interleave(P, N, C)
        self._geom_key = key
        return self._geom

    def render(self, view, W, H, out_w, out_h, sub=None, bg=None, fog=True, outline=False, quality="normal",
               transparent_bg=False):
        """Image (QImage, out_w × out_h) of the view's scene as it appears in a W × H widget;
        `sub` = (x, y, w, h) part of the widget to render (default: all)."""
        out_w = int(min(max(8, out_w), self.max_size))
        out_h = int(min(max(8, out_h), self.max_size))
        if not self.ctx.makeCurrent(self.surf):
            return None
        f = self.f
        ms, res = self._fbos(out_w, out_h)
        ms.bind()
        f.glViewport(0, 0, out_w, out_h)
        bgc = bg or (246 / 255, 247 / 255, 249 / 255)
        if transparent_bg:                        # premultiplied result for a transparent picture
            f.glClearColor(0.0, 0.0, 0.0, 0.0)
        else:
            f.glClearColor(bgc[0], bgc[1], bgc[2], 1.0)
        f.glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT)
        f.glEnable(GL_DEPTH_TEST)
        f.glEnable(GL_MULTISAMPLE)
        self.vao.bind()
        p = self.prog
        p.bind()
        # matrices: world → view (rotation about the center) → the widget's pixel mapping → NDC
        s = 0.52 * min(W, H) / view.extent * view.zoom
        cx, cy = W / 2 + view.pan.x(), H / 2 + view.pan.y()
        x0, y0, w, h = sub or (0, 0, W, H)
        R = view.R
        c = view.center
        Vm = np.eye(4)
        Vm[:3, :3] = R
        Vm[:3, 3] = -R @ c
        pos = view.positions()
        vz = (pos - c) @ R[2]
        zr = max(float(np.abs(vz).max()) + 8.0, 10.0)
        Pm = np.array([[2 * s / w, 0, 0, 2 * (cx - x0) / w - 1],
                       [0, 2 * s / h, 0, 1 - 2 * (cy - y0) / h],
                       [0, 0, -1 / zr, 0],
                       [0, 0, 0, 1]])
        mvp = Pm @ Vm
        _u(p, "mvp", QMatrix4x4(*mvp.ravel().tolist()))
        _u(p, "view", QMatrix4x4(*Vm.ravel().tolist()))
        L1 = np.array([-0.4, 0.55, 0.75])
        L1 /= np.linalg.norm(L1)
        L2 = np.array([0.6, -0.3, 0.5])
        L2 /= np.linalg.norm(L2)
        _u(p, "L1", QVector3D(*L1))
        _u(p, "L2", QVector3D(*L2))
        _u(p, "zNear", float(vz.min()))
        _u(p, "zFar", float(vz.max()))
        _u(p, "bg", QVector3D(*bgc[:3]))
        _u(p, "fogOn", 1.0 if fog else 0.0)
        _u(p, "alphaMul", 1.0)
        geom = self.scene(view, quality)
        # 1) outlines (inverted hull, black)
        if outline and len(geom):
            f.glEnable(GL_CULL_FACE)
            f.glCullFace(GL_FRONT)
            _u(p, "flatMode", 1)
            _u(p, "flatColor", QVector4D(0.06, 0.06, 0.06, 1.0))
            _u(p, "inflate", 0.028)
            self._draw("geom", geom)
            f.glDisable(GL_CULL_FACE)
        # 2) atoms + bonds: glossy (GaussView-like)
        _u(p, "flatMode", 0)
        _u(p, "inflate", 0.0)
        _u(p, "twoSided", 0.0)
        self._material(p, "atoms", getattr(view, "look", None))
        self._draw("geom", geom)
        # 3) surfaces: opaque ones, then translucent ones back to front without depth writes
        surfs = [sf for sf in view.surfaces if len(sf["tris"])]
        self._material(p, "surface")
        _u(p, "twoSided", 1.0)
        for k, sf in enumerate(surfs):
            if sf.get("alpha", 1.0) >= 0.999:
                self._draw(f"surf{k}", self._surface_data(sf, k))
        trans = [(k, sf) for k, sf in enumerate(surfs) if sf.get("alpha", 1.0) < 0.999]
        if trans:
            f.glEnable(GL_BLEND)
            # color: over-blending; alpha: accumulate coverage (keeps the image premultiplied-consistent)
            f.glBlendFuncSeparate(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA, GL_ONE, GL_ONE_MINUS_SRC_ALPHA)
            f.glDepthMask(False)
            data = np.concatenate([self._surface_data(sf, k) for k, sf in trans])
            tri = data.reshape(-1, 3, 10)
            z = (tri[:, :, :3].mean(axis=1) - c) @ R[2]
            tri = tri[np.argsort(z)]                       # far → near
            self._draw("trans", tri.reshape(-1, 10))
            f.glDepthMask(True)
            f.glDisable(GL_BLEND)
        p.release()
        self.vao.release()
        ms.release()
        from PySide6.QtOpenGL import QOpenGLFramebufferObject
        QOpenGLFramebufferObject.blitFramebuffer(res, ms)
        img = res.toImage(True)
        self.ctx.doneCurrent()
        return img

    def _surface_data(self, sf, k):
        vc = sf.get("vcolors")
        key = ("sd", id(sf["tris"]), sf["color"], round(float(sf.get("alpha", 1.0)), 3), id(vc))
        cache = sf.setdefault("_gpu", {})
        if key not in cache:
            T, N = sf["tris"], sf["normals"]
            if vc is not None and len(vc) == len(T):          # per-vertex colors (NCI)
                C = np.concatenate([np.asarray(vc, np.float32) / 255.0,
                                    np.full(T.shape[:2] + (1,), float(sf.get("alpha", 1.0)), np.float32)], axis=2)
            else:
                col = np.array([*(np.array(sf["color"]) / 255.0), float(sf.get("alpha", 1.0))], np.float32)
                C = np.broadcast_to(col, T.shape[:2] + (4,))
            cache.clear()
            cache[key] = interleave(T, N, C)
        return cache[key]

    @staticmethod
    def _material(p, kind, look=None):
        if kind == "atoms":            # glossy plastic, strong white highlight
            vals = dict(amb=0.30, dif=0.68, fill=0.18, spec=0.55, shin=60.0)
            if look:                   # View… window: shine, highlight size, shadows
                vals.update(spec=float(look.get("spec", 0.55)), shin=float(look.get("shin", 60.0)),
                            amb=float(look.get("amb", 0.30)))
                vals["dif"] = max(0.3, 0.98 - vals["amb"])
        else:                          # orbitals: softer, VMD "AOShiny"-like
            vals = dict(amb=0.28, dif=0.70, fill=0.22, spec=0.35, shin=40.0)
        for k, v in vals.items():
            _u(p, k, float(v))


def _look_key(view):
    lk = getattr(view, "look", None) or {}
    return repr((lk.get("atom_scale"), lk.get("bond_scale"), sorted(lk.get("colors", {}).items()),
                 lk.get("bond_mode"), lk.get("bond_color"), lk.get("orders", True)))


def _plane_offset(mol, pos, i, j):
    """Unit vector perpendicular to bond i–j in the plane of a neighbouring atom (for double bonds)."""
    d = pos[j] - pos[i]
    d /= np.linalg.norm(d) or 1
    for a, b in ((i, j), (j, i)):
        for nb in mol.GetAtomWithIdx(a).GetNeighbors():
            k = nb.GetIdx()
            if k == b:
                continue
            v = pos[k] - pos[a]
            v = v - (v @ d) * d
            nv = np.linalg.norm(v)
            if nv > 1e-3:
                return v / nv
    ref = np.array([0, 0, 1.0]) if abs(d[2]) < 0.9 else np.array([1.0, 0, 0])
    v = np.cross(d, ref)
    return v / np.linalg.norm(v)


def available():
    return Renderer.get() is not None

