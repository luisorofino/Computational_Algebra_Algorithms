# Implementa: cuerpo_fp, anillo_fp_x, cuerpo_fq, anillo_fq_x
# Representación: Fp como enteros mod p; polinomios/elementos como tuplas de coeficientes.
from typing import Tuple, List, Any
import random

# ============================== Utilidades ==============================

def _is_prime(p: int) -> bool:
    if p <= 1:
        return False
    if p <= 3:
        return True
    if p % 2 == 0 or p % 3 == 0:
        return False
    i = 5
    while i * i <= p:
        if p % i == 0 or p % (i + 2) == 0:
            return False
        i += 6
    return True

def _prime_factors(n: int) -> List[int]:
    i, res = 2, []
    m = n
    while i * i <= m:
        took = False
        while n % i == 0:
            n //= i
            took = True
        if took:
            res.append(i)
        i += 1
    if n > 1:
        res.append(n)
    return res

# =============================== Fp = Z/pZ ==============================

class cuerpo_fp:
    def __init__(self, p): # construye el cuerpo de p elementos Fp = Z/pZ
        if not isinstance(p, int):
            raise TypeError("p debe ser entero")
        if not _is_prime(p):
            raise ValueError("p debe ser primo")
        self.p = p

    def cero(self):        # devuelve el elemento 0
        return 0

    def uno(self):         # devuelve el elemento 1
        return 1 % self.p

    def elem_de_int(self, n): # fabrica el elemento dado por la clase de n
        return int(n) % self.p

    def elem_de_str(self, s): # fabrica el elemento a partir de un string
        s = s.replace(" ", "")
        s = str(s).strip()
        if s.startswith("(") and s.endswith(")"):
            s = s[1:-1]
        return self.elem_de_int(int(s))

    def conv_a_int(self, a):  # devuelve un entero entre 0 y p-1
        return int(a) % self.p

    def conv_a_str(self, a):
        return str(self.conv_a_int(a))

    def suma(self, a, b):     # a+b
        return (int(a) + int(b)) % self.p

    def inv_adit(self, a):    # -a
        return (-int(a)) % self.p

    def mult(self, a, b):     # a*b
        return (int(a) * int(b)) % self.p

    def pot(self, a, k):      # a^k (k entero)
        a = int(a) % self.p
        k = int(k)
        if k < 0:
            if a == 0:
                raise ZeroDivisionError("0 no tiene inverso en Fp")
            inv = pow(a, self.p - 2, self.p)
            return pow(inv, -k, self.p)
        return pow(a, k, self.p)

    def inv_mult(self, a):    # a^(-1)
        a = int(a) % self.p
        if a == 0:
            raise ZeroDivisionError("0 no tiene inverso multiplicativo en Fp")
        return pow(a, self.p - 2, self.p)  # Fermat

    def es_cero(self, a):     # a == 0
        return int(a) % self.p == 0

    def es_uno(self, a):      # a == 1
        return int(a) % self.p == (1 % self.p)

    def es_igual(self, a, b): # a == b
        return int(a) % self.p == int(b) % self.p

    def aleatorio(self):      # fabrica un elemento aleatorio con prob uniforme
        return random.randrange(self.p)

    def tabla_suma(self):     # devuelve la matriz de pxp (lista de listas) de la suma
        p = self.p
        return [[(i + j) % p for j in range(p)] for i in range(p)]

    def tabla_mult(self):     # devuelve la matriz de pxp (lista de listas) de la mult
        p = self.p
        return [[(i * j) % p for j in range(p)] for i in range(p)]

    def tabla_inv_adit(self): # devuelve una lista de long p con los inv_adit
        p = self.p
        return [(-i) % p for i in range(p)]

    def tabla_inv_mult(self): # devuelve una lista de long p con los inv_mult (en el índice 0 pone un '*')
        p = self.p
        t = ["*"]
        for a in range(1, p):
            t.append(self.inv_mult(a))
        return t

    def cuadrado_latino(self, a): # cuadrado latino a*i+j (con a != 0)
        a = self.conv_a_int(a)
        if a == 0:
            raise ValueError("a debe ser != 0")
        p = self.p
        return [[(a * i + j) % p for j in range(p)] for i in range(p)]

# =================== Anillo genérico de polinomios K[x] ====================

class _PolyRing:
    def __init__(self, K, var="x", base_int=None):
        self.K = K
        self.var = var
        if base_int is not None:
            self.base = int(base_int)
        else:
            if hasattr(K, "p"):
                self.base = K.p
            elif hasattr(K, "q"):
                self.base = K.q
            else:
                raise ValueError("No se pudo inferir base para conv_a_int.")

    # ---- normalización y básicos ----
    def _norm(self, a: Tuple[Any, ...]) -> Tuple[Any, ...]:
        L = list(a)
        while len(L) > 1 and self.K.es_cero(L[-1]):
            L.pop()
        return tuple(L) if L else (self.K.cero(),)

    def cero(self):
        return (self.K.cero(),)

    def uno(self):
        return (self.K.uno(),)

    def elem_de_tuple(self, a):
        if not a:
            return self.cero()
        return self._norm(tuple(a))

    def elem_de_int(self, n: int):
        n = int(n)
        if n < 0:
            raise ValueError("elem_de_int espera entero no negativo")
        if n == 0:
            return self.cero()
        coeffs = []
        b = self.base
        while n > 0:
            coeffs.append(self.K.elem_de_int(n % b))
            n //= b
        return self._norm(tuple(coeffs))

    def elem_de_str(self, s: str):
        s = s.replace(" ", "")
        if s in ("", "0"):
            return self.cero()
        if s == "1":
            return self.uno()
        # trocear por + y - manteniendo signo
        tokens = []
        i = 0
        sign = 1
        while i < len(s):
            if s[i] == "+":
                sign = 1; i += 1
            elif s[i] == "-":
                sign = -1; i += 1
            else:
                j = i + 1
                while j < len(s) and s[j] not in "+-":
                    j += 1
                tokens.append((sign, s[i:j])); i = j
        coeffs = {}
        x = self.var
        for sign, tok in tokens:
            if x not in tok:
                coef = self.K.elem_de_str(tok) if hasattr(self.K, "elem_de_str") else self.K.elem_de_int(int(tok))
                if sign == -1: coef = self.K.inv_adit(coef)
                deg = 0
            else:
                parts = tok.split(x)
                cpart = parts[0]
                if cpart in ("", "+"):
                    coef = self.K.uno()
                elif cpart == "-":
                    coef = self.K.inv_adit(self.K.uno())
                else:
                    coef = self.K.elem_de_str(cpart) if hasattr(self.K, "elem_de_str") else self.K.elem_de_int(int(cpart))
                if len(parts) == 1 or parts[1] == "":
                    deg = 1
                else:
                    if parts[1].startswith("^"):
                        deg = int(parts[1][1:])
                    else:
                        deg = 1
                if sign == -1: coef = self.K.inv_adit(coef)
            coeffs[deg] = self.K.suma(coeffs.get(deg, self.K.cero()), coef)
        maxd = max(coeffs.keys()) if coeffs else 0
        out = [self.K.cero()] * (maxd + 1)
        for d, c in coeffs.items():
            out[d] = c
        return self._norm(tuple(out))

    def conv_a_tuple(self, a):
        return self._norm(tuple(a))

    def conv_a_int(self, a):
        res = 0
        B = self.base
        pw = 1
        for c in a:
            res += self.K.conv_a_int(c) * pw
            pw *= B
        return res

    def conv_a_str(self, a):
        terms = []
        for i, c in enumerate(a):
            if self.K.es_cero(c): continue
            cs = self.K.conv_a_str(c)
            if i == 0:
                terms.append(f"{cs}")
            elif i == 1:
                terms.append(f"{self.var}" if self.K.es_uno(c) else f"{cs}{self.var}")
            else:
                terms.append(f"{self.var}^{i}" if self.K.es_uno(c) else f"{cs}{self.var}^{i}")
        return "0" if not terms else " + ".join(reversed(terms))

    def suma(self, a, b):
        n = max(len(a), len(b))
        res = []
        for i in range(n):
            ca = a[i] if i < len(a) else self.K.cero()
            cb = b[i] if i < len(b) else self.K.cero()
            res.append(self.K.suma(ca, cb))
        return self._norm(tuple(res))

    def inv_adit(self, a):
        return self._norm(tuple(self.K.inv_adit(c) for c in a))

    def mult(self, a, b):
        res = [self.K.cero()] * (len(a) + len(b) - 1)
        for i, ca in enumerate(a):
            if self.K.es_cero(ca): continue
            for j, cb in enumerate(b):
                if self.K.es_cero(cb): continue
                res[i + j] = self.K.suma(res[i + j], self.K.mult(ca, cb))
        return self._norm(tuple(res))

    def mult_por_escalar(self, a, e):
        return self._norm(tuple(self.K.mult(c, e) for c in a))

    def grado(self, a):
        d = len(a) - 1
        while d > 0 and self.K.es_cero(a[d]):
            d -= 1
        return d

    def _lc(self, a):
        return a[self.grado(a)]

    def _monic(self, a):
        a = self._norm(a)
        lc = self._lc(a)
        if self.K.es_uno(lc):
            return a
        inv = self.K.inv_mult(lc)
        return self.mult_por_escalar(a, inv)

    def divmod(self, a, b):
        if all(self.K.es_cero(c) for c in b):
            raise ZeroDivisionError("División por 0")
        a = self._norm(a); b = self._norm(b)
        m = self.grado(a); n = self.grado(b)
        if m < n:
            return (self.cero(), a)
        q = [self.K.cero()] * (m - n + 1)
        r = list(a)
        inv_lc = self.K.inv_mult(self._lc(b))
        while self.grado(tuple(r)) >= n and not all(self.K.es_cero(c) for c in r):
            tdeg = self.grado(tuple(r)) - n
            coef = self.K.mult(r[self.grado(tuple(r))], inv_lc)
            q[tdeg] = self.K.suma(q[tdeg], coef)
            for i in range(n + 1):
                r[i + tdeg] = self.K.suma(r[i + tdeg], self.K.inv_adit(self.K.mult(coef, b[i])))
        return (self._norm(tuple(q)), self._norm(tuple(r)))

    def div(self, a, b):
        q, _ = self.divmod(a, b)
        return q

    def mod(self, a, b):
        _, r = self.divmod(a, b)
        return r

    def gcd(self, a, b):
        a = self._norm(a); b = self._norm(b)
        while not (len(b) == 1 and self.K.es_cero(b[0])):
            a, b = b, self.mod(a, b)
        return self._monic(a)

    def gcd_ext(self, a, b):
        a = self._norm(a); b = self._norm(b)
        x0, x1 = self.uno(), self.cero()
        y0, y1 = self.cero(), self.uno()
        while not (len(b) == 1 and self.K.es_cero(b[0])):
            q, r = self.divmod(a, b)
            a, b = b, r
            x0, x1 = x1, self.suma(x0, self.inv_adit(self.mult(q, x1)))
            y0, y1 = y1, self.suma(y0, self.inv_adit(self.mult(q, y1)))
        # a es el gcd NO mónico todavía
        lc = self._lc(a)                 # coeficiente "líder" de a
        s = self.K.inv_mult(lc)          # escalar de monicización (lc^{-1})
        g  = self.mult_por_escalar(a, s) # g mónico
        x0 = self.mult_por_escalar(x0, s)
        y0 = self.mult_por_escalar(y0, s)
        return g, x0, y0


    def inv_mod(self, a, b):
        g, x, _ = self.gcd_ext(a, b)
        if not (len(g) == 1 and self.K.es_uno(g[0])):
            raise ZeroDivisionError("No invertible módulo b")
        return self.mod(x, b)

    def pot_mod(self, a, k, b):
        k = int(k)
        if k < 0:
            return self.pot_mod(self.inv_mod(a, b), -k, b)
        res = self.uno()
        base = self.mod(a, b)
        e = k
        while e > 0:
            if e & 1:
                res = self.mod(self.mult(res, base), b)
            base = self.mod(self.mult(base, base), b)
            e >>= 1
        return res

    def es_cero(self, a):
        return len(a) == 1 and self.K.es_cero(a[0])

    def es_uno(self, a):
        return len(a) == 1 and self.K.es_uno(a[0])

    def es_igual(self, a, b):
        A = self._norm(a)
        B = self._norm(b)
        if len(A) != len(B):
            return False
        for ca, cb in zip(A, B):
            if not self.K.es_igual(ca, cb):
                return False
        return True

   # ---- derivada formal ----
    def _deriv(self, f):
        F = self._norm(f)
        if len(F) <= 1:
            return self.cero()
        out = []
        fp_body = getattr(self.K, "fp", self.K) 
        
        # d/dx (sum c_i x^i) = sum_{i>=1} i*c_i x^{i-1}
        for i in range(1, len(F)):
            scalar_fp = fp_body.elem_de_int(i)
            scalar_K = self.K.elem_de_str(str(scalar_fp))
            out.append(self.K.mult(F[i], scalar_K))            
        return self._norm(tuple(out))
    def _X(self):
        return (self.K.cero(), self.K.uno())

    def _qsize(self):
        return self.base

    def es_irreducible(self, f):
        # normalizar a mónico
        f = self._monic(self._norm(f))
        n = self.grado(f)
        if n <= 0:
            return False
        if n == 1:
            return True
            
        # (a) square-free: gcd(f, f') == 1
        if not self.es_uno(self.gcd(f, self._deriv(f))):
            return False
        q = self._qsize()
        X = self._X()
        # (b) para cada primo r | n: gcd(f, x^{q^{n/r}} - x) == 1
        for r in set(_prime_factors(n)):
            h = self.pot_mod(X, pow(q, n // r), f)
            h = self.suma(h, self.inv_adit(X))   # x^{q^{n/r}} - x (mod f)
            if not self.es_uno(self.gcd(f, h)):
                return False
        # (c) x^{q^n} - x ≡ 0 (mod f)
        h = self.pot_mod(X, pow(q, n), f)
        h = self.suma(h, self.inv_adit(X))
        return self.es_cero(h)

    # ---- Factorización simple (fallback enumerativo) ----
    def _enumerar_monic(self, grado: int):
        if grado <= 0:
            return
        B = self.base
        total = B ** grado
        for n in range(total):
            coeffs = []
            t = n
            for _ in range(grado):
                coeffs.append(self.K.elem_de_int(t % B))
                t //= B
            coeffs.append(self.K.uno())  # líder 1
            yield self._norm(tuple(coeffs))

        # ================== Factorización Cantor–Zassenhaus (sobre F_q[x]) ==================

    def _random_poly_lt(self, deg_limit):
        if deg_limit <= 0:
            return self.uno()
        coeffs = [self.K.cero() for _ in range(deg_limit)]
        # al menos un coeficiente no nulo
        any_nonzero = False
        for i in range(deg_limit):
            c = self.K.elem_de_int(random.randrange(self.base))
            coeffs[i] = c
            any_nonzero |= (not self.K.es_cero(c))
        if not any_nonzero:
            coeffs[0] = self.K.uno()
        return self._norm(tuple(coeffs))

    def _poly_pth_root_coeffs(self, h_g):
        p = getattr(self.K, "p", None) or getattr(self.K.fp, "p", None)
        if not p:
            raise ValueError("No se pudo determinar la característica p.")

        # n = grado de la extensión. Es 1 para Fp.
        n = getattr(self.K, "n", 1) 

        if n == 1:
            return h_g # En Fp, c^{1/p} = c

        # En Fq (q=p^n), c^{1/p} = c^{p^{n-1}}
        exp = pow(p, n - 1)

        h_coeffs = []
        for b_k in h_g:
            h_coeffs.append(self.K.pot(b_k, exp)) # b_k^{p^{n-1}}

        return self._norm(tuple(h_coeffs))

    def _squarefree_decomp(self, f):
        f = self._monic(self._norm(f))
        if self.grado(f) <= 0:
            return []
        K0 = self._deriv(f)
        if self.es_cero(K0):
            print(f"[DEBUG] SFD: Derivada 0 detectada en {self.conv_a_str(f)}")
            # f es g(x^p) para algún g; tomar raíz p-ésima de coeficientes y exponentes
            p = getattr(self.K, "p", None) or getattr(self.K.fp, "p", None)
            if not p:
                raise ValueError("No se pudo determinar la característica p para raíz p-ésima.")

            g_coeffs = []
            for i in range(0, len(f), p):
                g_coeffs.append(f[i])
            g = self._norm(tuple(g_coeffs))

            sfd = self._squarefree_decomp(g)

            res_rooted = []
            for (h_g, m) in sfd:
                h = self._poly_pth_root_coeffs(h_g)
                res_rooted.append((h, m * p))
            return res_rooted

        # algoritmo estándar SFD
        res = []
        i = 1
        g = self.gcd(f, K0)
        w = self.div(f, g)
        while not self.es_uno(w):
            y = self.gcd(w, g)
            fi = self.div(w, y)
            if self.grado(fi) > 0:
                res.append((self._monic(fi), i))
            w = y
            g = self.div(g, y)
            i += 1
        if not self.es_uno(g):
            # parte p-ésima: tomar raíz p-ésima y multiplicidades * p
            p = getattr(self.K, "p", None) or getattr(self.K.fp, "p", None)
            if not p:
                raise ValueError("No se pudo determinar la característica p para raíz p-ésima.")

            gp_coeffs = []
            for j in range(0, len(g), p):
                gp_coeffs.append(g[j])
            gp = self._norm(tuple(gp_coeffs))

            tail = self._squarefree_decomp(gp)

            tail_rooted = []
            for (h_g, m) in tail:
                h = self._poly_pth_root_coeffs(h_g) # Aplicar raíz p-ésima a coeficientes
                tail_rooted.append((h, m * p))
            res.extend(tail_rooted)
        return res

    def _ddf(self, f):
        f = self._monic(self._norm(f))
        n = self.grado(f)
        X = self._X()
        res = []
        h = X  # h = x^{q^d} (mod f), empezando con d=1 (Frobenius iterado)
        for d in range(1, n // 2 + 1):
            # h <- h^{q} mod f  (ahora h = x^{q^d} mod f)
            h = self.pot_mod(h, self.base, f)
            g = self.gcd(self.suma(h, self.inv_adit(X)), f)  # gcd(h - x, f)
            if not self.es_uno(g):
                res.append((self._monic(g), d))
                f = self.div(f, g)
                h = self.mod(h, f)  # reducir h módulo el nuevo f
            if self.es_uno(f):
                break
        if not self.es_uno(f):  # lo que queda tiene grado > n/2; todo de un mismo grado >= n/2
            res.append((self._monic(f), self.grado(f)))  # su "d" real lo tratará EDF
        return res

    def _edf_cz(self, f, d):
        f = self._monic(self._norm(f))
        if self.grado(f) == d:
            return [f]
        q = self.base
        exp = (q ** d - 1) // 2
        while True:
            a = self._random_poly_lt(self.grado(f))
            if self.es_cero(a):
                continue
            # b = a^{(q^d-1)/2} mod f
            b = self.pot_mod(a, exp, f)
            # g = gcd(b - 1, f)
            g = self.gcd(self.suma(b, self.inv_adit(self.uno())), f)
            if self.es_uno(g) or self.es_igual(g, f):
                # división trivial
                continue
            # dividimos y recursión
            left = self._edf_cz(g, d)
            right = self._edf_cz(self.div(f, g), d)
            return left + right

    def factorizar(self, f):
        f_orig_str = self.conv_a_str(f)
        f = self._monic(self._norm(f))
        if self.grado(f) <= 0:
            return []
        # 1) SFD
        sfd = self._squarefree_decomp(f)  # [(fi, i)]
        out = []
        for fi, mult in sfd:
            if self.es_uno(fi):
                continue
            if self.grado(fi) == 1:
                out.append((self._monic(fi), mult))
                continue
            # 2) DDF
            ddf = self._ddf(fi)  # [(F_d, d)] con F_d producto de irreducibles de grado d
            for Fd, d in ddf:
                if self.grado(Fd) == d:
                    out.append((self._monic(Fd), mult))
                else:
                    # 3) EDF 
                    for g in self._edf_cz(Fd, d):
                        out.append((self._monic(g), mult))
        # ordenar por grado para compatibilidad con tu salida anterior
        out.sort(key=lambda x: self.grado(x[0]))
        # combinar iguales (por si acaso)
        acc = {}
        for fac, k in out:
            fac = self._monic(fac)
            acc[fac] = acc.get(fac, 0) + k
        return sorted(acc.items(), key=lambda x: self.grado(x[0]))


# =========================== Fp[x] como clase pedida ========================

class anillo_fp_x:
    def __init__(self, fp, var='x'): # construye el anillo Fp[var]
        if not isinstance(fp, cuerpo_fp):
            raise TypeError("fp debe ser instancia de cuerpo_fp")
        self.fp = fp
        self.var = var
        self._R = _PolyRing(fp, var=var, base_int=fp.p)

    def cero(self):                 # 0
        return self._R.cero()

    def uno(self):                  # 1
        return self._R.uno()

    def elem_de_tuple(self, a):     # fabrica un polinomio a partir de la tupla (a0, a1, ...)
        return self._R.elem_de_tuple(a)

    def elem_de_int(self, a):       # fabrica un polinomio a partir de los dígitos de a en base p
        return self._R.elem_de_int(a)

    def elem_de_str(self, s):       # fabrica un polinomio a partir de un string 
        return self._R.elem_de_str(s)

    def conv_a_tuple(self, a):      # devuelve la tupla de coeficientes
        return self._R.conv_a_tuple(a)

    def conv_a_int(self, a):        # devuelve el entero correspondiente al polinomio
        return self._R.conv_a_int(a)

    def conv_a_str(self, a):        
        return self._R.conv_a_str(a)

    def suma(self, a, b):           # a+b
        return self._R.suma(a, b)

    def inv_adit(self, a):          # -a
        return self._R.inv_adit(a)

    def mult(self, a, b):           # a*b
        return self._R.mult(a, b)

    def mult_por_escalar(self, a, e): # a*e (con e en Z/pZ)
        return self._R.mult_por_escalar(a, e)

    def divmod(self, a, b):        # devuelve q,r tales que a=bq+r y deg(r)<deg(b)
        return self._R.divmod(a, b)

    def div(self, a, b):           # q
        return self._R.div(a, b)

    def mod(self, a, b):           # r
        return self._R.mod(a, b)

    def grado(self, a):            # deg(a)
        return self._R.grado(a)

    def gcd(self, a, b):           # devuelve g = gcd(a,b) mónico
        return self._R.gcd(a, b)

    def gcd_ext(self, a, b):       # devuelve g,x,y tales que g=ax+by, g=gcd(a,b) mónico
        return self._R.gcd_ext(a, b)

    def inv_mod(self, a, b):       # devuelve x tal que ax = 1 mod b
        return self._R.inv_mod(a, b)

    def pot_mod(self, a, k, b):    # a^k mod b
        return self._R.pot_mod(a, k, b)

    def es_cero(self, a):          # a == 0
        return self._R.es_cero(a)

    def es_uno(self, a):           # a == 1
        return self._R.es_uno(a)

    def es_igual(self, a, b):      # a == b
        return self._R.es_igual(a, b)

    def es_irreducible(self, f):   # test de irreducibilidad de Rabin
        return self._R.es_irreducible(f)

    def factorizar(self, f):       # factorización
        return self._R.factorizar(f)

# =========================== Cuerpo Fq = Fp[a]/(g) ==========================

class cuerpo_fq:
    def __init__(self, fp, g, var='a'): # construye el cuerpo Fp[var]/<g(var)>
        if not isinstance(fp, cuerpo_fp):
            raise TypeError("fp debe ser instancia de cuerpo_fp")
        self.fp = fp
        self.var = var
        self.R = anillo_fp_x(fp, var=var)
        if not isinstance(g, tuple):
            raise TypeError("g debe ser un elemento del anillo Fp[%s] (tupla de coeficientes)" % var)
        g = self.R.conv_a_tuple(g)
        if self.R.grado(g) <= 0:
            raise ValueError("g debe tener grado >= 1")
        if not self.R.es_irreducible(g):
            raise ValueError("g debe ser irreducible sobre Fp")
        self.g = self.R.gcd(g, g)  # mónico
        self.n = self.R.grado(self.g)
        self.q = fp.p ** self.n  # tamaño del cuerpo

    # elementos como tuplas de longitud <= n con coeficientes en Fp
    def _norm(self, a: Tuple[int, ...]) -> Tuple[int, ...]:
        a = tuple(self.fp.elem_de_int(c) for c in a)
        if len(a) <= self.n:
            L = list(a)
            while len(L) > 1 and self.fp.es_cero(L[-1]):
                L.pop()
            return tuple(L) if L else (self.fp.cero(),)
        A = self.R.elem_de_tuple(a)
        _, r = self.R.divmod(A, self.g)
        return self.R.conv_a_tuple(r)

    def cero(self):                # 0
        return (self.fp.cero(),)

    def uno(self):                 # 1
        return (self.fp.uno(),)

    def elem_de_tuple(self, a):    # fabrica elemento a partir de tupla de coeficientes
        return self._norm(tuple(a))

    def elem_de_int(self, a):      # fabrica elemento a partir de entero (base p)
        n = int(a)
        if n < 0:
            raise ValueError("elem_de_int espera entero no negativo")
        if n == 0:
            return self.cero()
        coeffs = []
        b = self.fp.p
        while n > 0:
            coeffs.append(self.fp.elem_de_int(n % b))
            n //= b
        return self._norm(tuple(coeffs))

    def elem_de_str(self, s):      # fabrica elemento parseando string
        s = str(s)
        if self.var != 'x':
            s = s.replace('X', 'x')           # normaliza X -> x
            s = s.replace('x', self.var)      

        P = anillo_fp_x(self.fp, var=self.var)
        pol = P.elem_de_str(s)
        return self.elem_de_tuple(P.conv_a_tuple(pol))


    def conv_a_tuple(self, a):     # devuelve tupla de coeficientes sin ceros "extra"
        return self._norm(tuple(a))

    def conv_a_int(self, a):       # devuelve el entero correspondiente (base p)
        res = 0
        B = self.fp.p
        pw = 1
        for c in a:
            res += self.fp.conv_a_int(c) * pw
            pw *= B
        return res

    def conv_a_str(self, a):      
        P = anillo_fp_x(self.fp, var=self.var)
        return P.conv_a_str(a)

    def suma(self, a, b):          # a+b
        n = max(len(a), len(b))
        out = []
        for i in range(n):
            ca = a[i] if i < len(a) else self.fp.cero()
            cb = b[i] if i < len(b) else self.fp.cero()
            out.append(self.fp.suma(ca, cb))
        return self._norm(tuple(out))

    def inv_adit(self, a):         # -a
        return self._norm(tuple(self.fp.inv_adit(c) for c in a))

    def mult(self, a, b):          # a*b
        A = self.R.elem_de_tuple(a)
        B = self.R.elem_de_tuple(b)
        prod = self.R.mult(A, B)
        _, r = self.R.divmod(prod, self.g)
        return self.R.conv_a_tuple(r)

    def pot(self, a, k):           # a^k (k entero)
        k = int(k)
        if k < 0:
            return self.pot(self.inv_mult(a), -k)
        res = self.uno()
        base = self.elem_de_tuple(a)
        e = k
        while e > 0:
            if e & 1:
                res = self.mult(res, base)
            base = self.mult(base, base)
            e >>= 1
        return res

    def inv_mult(self, a):         # a^(-1)
        if self.es_cero(a):
            raise ZeroDivisionError("0 no es invertible en Fq")
        A = self.R.elem_de_tuple(a)
        inv = self.R.inv_mod(A, self.g)
        return self.R.conv_a_tuple(inv)

    def es_cero(self, a):          # a == 0
        return len(a) == 1 and self.fp.es_cero(a[0])

    def es_uno(self, a):           # a == 1
        return len(a) == 1 and self.fp.es_uno(a[0])

    def es_igual(self, a, b):      # a == b
        A = self._norm(tuple(a))
        B = self._norm(tuple(b))
        if len(A) != len(B):
            return False
        for ca, cb in zip(A, B):
            if not self.fp.es_igual(ca, cb):
                return False
        return True

    def aleatorio(self):           # devuelve un elemento aleatorio con prob uniforme
        n = random.randrange(self.q)
        return self.elem_de_int(n)

    def tabla_suma(self):          # matriz de qxq correspondiente a la suma (notación int)
        q = self.q
        elems = [self.elem_de_int(i) for i in range(q)]
        return [[self.conv_a_int(self.suma(elems[i], elems[j])) for j in range(q)] for i in range(q)]

    def tabla_mult(self):          # matriz de qxq correspondiente a la mult (notación int)
        q = self.q
        elems = [self.elem_de_int(i) for i in range(q)]
        return [[self.conv_a_int(self.mult(elems[i], elems[j])) for j in range(q)] for i in range(q)]

    def tabla_inv_adit(self):      # lista de inv_adit (notación int)
        q = self.q
        return [self.conv_a_int(self.inv_adit(self.elem_de_int(i))) for i in range(q)]

    def tabla_inv_mult(self):      # lista de inv_mult (notación int)
        q = self.q
        t = ["*"]
        for i in range(1, q):
            inv = self.inv_mult(self.elem_de_int(i))
            t.append(self.conv_a_int(inv))
        return t

    def cuadrado_latino(self, a):  # cuadrado latino para a != 0 (notación int)
        a = self.elem_de_tuple(a) if isinstance(a, tuple) else self.elem_de_int(int(a))
        if self.es_cero(a):
            raise ValueError("a debe ser != 0")
        q = self.q
        elems = [self.elem_de_int(i) for i in range(q)]
        return [[ self.conv_a_int(self.suma(self.mult(a, elems[i]), elems[j])) for j in range(q)] for i in range(q)]

# ============================ Anillo Fq[x] ==================================

class anillo_fq_x:
    def __init__(self, fq, var='x'): # Fq[var], var debe ser distinta que la de fq
        if not isinstance(fq, cuerpo_fq):
            raise TypeError("fq debe ser instancia de cuerpo_fq")
        if var == fq.var:
            var = var + "_x"
        self.fq = fq
        self.var = var
        self._R = _PolyRing(fq, var=var, base_int=fq.q)

    def cero(self):                # 0
        return self._R.cero()

    def uno(self):                 # 1
        return self._R.uno()

    def elem_de_tuple(self, a):
        return self._R.elem_de_tuple(a)

    def elem_de_int(self, a):
        return self._R.elem_de_int(a)

    def elem_de_str(self, s):
        return self._R.elem_de_str(s)

    def conv_a_tuple(self, a):
        return self._R.conv_a_tuple(a)

    def conv_a_int(self, a):
        return self._R.conv_a_int(a)

    def conv_a_str(self, a):
        return self._R.conv_a_str(a)

    def suma(self, a, b):
        return self._R.suma(a, b)

    def inv_adit(self, a):
        return self._R.inv_adit(a)

    def mult(self, a, b):
        return self._R.mult(a, b)

    def mult_por_escalar(self, a, e):
        return self._R.mult_por_escalar(a, e)

    def divmod(self, a, b):
        return self._R.divmod(a, b)

    def div(self, a, b):
        return self._R.div(a, b)

    def mod(self, a, b):
        return self._R.mod(a, b)

    def grado(self, a):
        return self._R.grado(a)

    def gcd(self, a, b):
        return self._R.gcd(a, b)

    def gcd_ext(self, a, b):
        return self._R.gcd_ext(a, b)

    def inv_mod(self, a, b):
        return self._R.inv_mod(a, b)

    def pot_mod(self, a, k, b):
        return self._R.pot_mod(a, k, b)

    def es_cero(self, a):
        return self._R.es_cero(a)

    def es_uno(self, a):
        return self._R.es_uno(a)

    def es_igual(self, a, b):
        return self._R.es_igual(a, b)

    def es_irreducible(self, f):
        return self._R.es_irreducible(f)

    def factorizar(self, f):
        return self._R.factorizar(f)
