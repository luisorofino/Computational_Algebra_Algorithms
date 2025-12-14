# para esta actividad necesitamos la anterior (cuerpos_finitos.py)
import cuerpos_finitos as cf
import random

# ============================================================================
# FUNCIONES AUXILIARES GENÉRICAS
# ============================================================================

def _deriv(ring, f):
    coeffs = ring.conv_a_tuple(f)
    if len(coeffs) <= 1:
        return ring.cero()
    out = []
    field = ring.fp if hasattr(ring, 'fp') and not hasattr(ring, 'fq') else ring.fq
    for i in range(1, len(coeffs)):
        scalar = field.elem_de_int(i)
        val = field.mult(coeffs[i], scalar)
        out.append(val)
    return ring.elem_de_tuple(tuple(out))

def _monic(ring, f):
    if ring.es_cero(f): 
        return f
    lc = ring.conv_a_tuple(f)[-1]
    field = ring.fp if hasattr(ring, 'fp') and not hasattr(ring, 'fq') else ring.fq
    if field.es_uno(lc):
        return f
    inv = field.inv_mult(lc)
    return ring.mult_por_escalar(f, inv)

def _pth_root_poly(ring, f):
    if hasattr(ring, 'fq'):
        p = ring.fq.fp.p
        n = ring.fq.n
        field = ring.fq
        exponent = p**(n-1)
    else:
        p = ring.fp.p
        field = ring.fp
        exponent = 1 
    coeffs = ring.conv_a_tuple(f)
    new_coeffs = []
    for i in range(0, len(coeffs), p):
        c = coeffs[i]
        root_c = c if exponent == 1 else field.pot(c, exponent)
        new_coeffs.append(root_c)
    return ring.elem_de_tuple(tuple(new_coeffs))

def _deduplicar_factores(ring, lista_factores):
    unicos = []
    for f in lista_factores:
        f = _monic(ring, f)
        ya_existe = False
        for u in unicos:
            if ring.es_igual(f, u):
                ya_existe = True
                break
        if not ya_existe:
            unicos.append(f)
    return unicos

def _sqfree_fact_generic(ring, f):
    f = _monic(ring, f)
    if ring.grado(f) <= 0:
        return ring.uno()
    
    derivada = _deriv(ring, f)
    if ring.es_cero(derivada):
        g = _pth_root_poly(ring, f)
        return _sqfree_fact_generic(ring, g)
    
    g = ring.gcd(f, derivada)
    w = ring.div(f, g)
    
    if ring.es_uno(g):
        return w

    y = _sqfree_fact_generic(ring, g)
    #LCM para asegurar limpieza
    prod = ring.mult(w, y)
    common = ring.gcd(w, y)
    res = ring.div(prod, common)
    return _monic(ring, res)

def _didegr_fact_generic(ring, g):
    f = _monic(ring, g)
    n = ring.grado(f)
    
    if hasattr(ring, 'fq'):
        q = ring.fq.q
    else:
        q = ring.fp.p
        
    X = ring.elem_de_tuple((ring.fp.cero() if hasattr(ring,'fp') and not hasattr(ring,'fq') else ring.fq.cero(), 
                            ring.fp.uno()  if hasattr(ring,'fp') and not hasattr(ring,'fq') else ring.fq.uno()))
    
    factors = []
    h_poly = X 
    d = 1
    
    while ring.grado(f) >= 2 * d:
        h_poly = ring.pot_mod(h_poly, q, f)
        term = ring.suma(h_poly, ring.inv_adit(X))
        g_d = ring.gcd(term, f)
        
        if not ring.es_uno(g_d):
            factors.append(g_d)
            f = ring.div(f, g_d)
            h_poly = ring.mod(h_poly, f)
        else:
            factors.append(ring.uno())
        d += 1
        
    if not ring.es_uno(f):
        curr_deg_f = ring.grado(f)
        while len(factors) < curr_deg_f - 1:
            factors.append(ring.uno())
        factors.append(f)
    
    return factors

def _random_poly(ring, degree):
    coeffs = []
    field = ring.fp if hasattr(ring, 'fp') and not hasattr(ring, 'fq') else ring.fq
    for _ in range(degree):
        coeffs.append(field.aleatorio())
    return ring.elem_de_tuple(tuple(coeffs))

def _eqdegr_fact_generic(ring, r, h):
    h = _monic(ring, h)
    if ring.grado(h) == 0:
        return []
    if ring.grado(h) == r:
        return [h]
    
    if hasattr(ring, 'fq'):
        q = ring.fq.q
    else:
        q = ring.fp.p
        
    exponent = (pow(q, r) - 1) // 2
    queue = [h]
    raw_factors = []
    
    while len(queue) > 0:
        curr = queue.pop(0)
        if ring.grado(curr) == r:
            raw_factors.append(curr)
            continue
        
        a = _random_poly(ring, ring.grado(curr)) 
        if ring.es_cero(a):
            queue.append(curr)
            continue
            
        g_val = ring.pot_mod(a, exponent, curr)
        g_val = ring.suma(g_val, ring.inv_adit(ring.uno()))
        
        divisor = ring.gcd(g_val, curr)
        
        if ring.es_uno(divisor) or ring.es_igual(divisor, curr):
            queue.append(curr) 
        else:
            queue.append(divisor)
            queue.append(ring.div(curr, divisor))
            
    return _deduplicar_factores(ring, raw_factors)

def _multiplicidad_generic(ring, f, u):
    count = 0
    curr_f = f
    while not ring.es_cero(curr_f):
        q, r = ring.divmod(curr_f, u)
        if ring.es_cero(r):
            count += 1
            curr_f = q
        else:
            break
    return count

# ============================================================================
# IMPLEMENTACIÓN Fp[x] 
# ============================================================================

def sqfree_fact_fpx(fpx, f): return _sqfree_fact_generic(fpx, f)
def didegr_fact_fpx(fpx, g): return _didegr_fact_generic(fpx, g)
def eqdegr_fact_fpx(fpx, r, h): return _eqdegr_fact_generic(fpx, r, h)
def multiplicidad_fpx(fpx, f, u): return _multiplicidad_generic(fpx, f, u)

def fact_fpx(fpx, f):                     
    g = sqfree_fact_fpx(fpx, f)
    h = didegr_fact_fpx(fpx, g)
    irreducibles = []
    for r in range(len(h)):
        if fpx.grado(h[r]) > 0:
            irreducibles += eqdegr_fact_fpx(fpx, r+1, h[r])
    factorizacion = []
    for u in irreducibles:
        e = multiplicidad_fpx(fpx, f, u)
        factorizacion += [(u,e)]
    return factorizacion

cf.anillo_fp_x.factorizar = fact_fpx

# ============================================================================
# IMPLEMENTACIÓN Fq[x]
# ============================================================================

def sqfree_fact_fqx(fqx, f): return _sqfree_fact_generic(fqx, f)
def didegr_fact_fqx(fqx, g): return _didegr_fact_generic(fqx, g)
def eqdegr_fact_fqx(fqx, r, h): return _eqdegr_fact_generic(fqx, r, h)
def multiplicidad_fqx(fqx, f, u): return _multiplicidad_generic(fqx, f, u)

def fact_fqx(fqx, f):                     
    g = sqfree_fact_fqx(fqx, f)
    h = didegr_fact_fqx(fqx, g)
    irreducibles = []
    for r in range(len(h)):
        if fqx.grado(h[r]) > 0:
            irreducibles += eqdegr_fact_fqx(fqx, r+1, h[r])
    factorizacion = []
    for u in irreducibles:
        e = multiplicidad_fqx(fqx, f, u)
        factorizacion += [(u,e)]
    return factorizacion

cf.anillo_fq_x.factorizar = fact_fqx