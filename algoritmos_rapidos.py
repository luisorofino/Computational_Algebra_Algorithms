# algoritmos_rapidos.py
import cuerpos_finitos as cf

def _poly_mult_karatsuba_generic(field, a_coeffs, b_coeffs):

    len_a = len(a_coeffs)
    len_b = len(b_coeffs)    
    #Normalización de longitudes    
    if len_a <= 32 or len_b <= 32:
        deg_res = len_a + len_b - 2
        if deg_res < 0: return [field.cero()]
        res = [field.cero()] * (len_a + len_b - 1)
        for i in range(len_a):
            if field.es_cero(a_coeffs[i]): continue
            for j in range(len_b):
                val = field.mult(a_coeffs[i], b_coeffs[j])
                res[i+j] = field.suma(res[i+j], val)
        return res

    #Punto de corte
    m = max(len_a, len_b)
    m2 = m // 2

    #Dividir polinomios
    low_a = a_coeffs[:m2]
    high_a = a_coeffs[m2:]
    low_b = b_coeffs[:m2]
    high_b = b_coeffs[m2:]

    #Recursión
    z0 = _poly_mult_karatsuba_generic(field, low_a, low_b)      #low_a * low_b
    z2 = _poly_mult_karatsuba_generic(field, high_a, high_b)    #high_a * high_b
    
    sum_a = _vec_add(field, low_a, high_a)
    sum_b = _vec_add(field, low_b, high_b)
    z1_raw = _poly_mult_karatsuba_generic(field, sum_a, sum_b)
    
    z1 = _vec_sub(field, _vec_sub(field, z1_raw, z0), z2)

    total_len = len_a + len_b - 1
    result = [field.cero()] * total_len

    _add_into(field, result, z0, 0)
    _add_into(field, result, z1, m2)
    _add_into(field, result, z2, 2*m2)
    
    return result

def _vec_add(field, v1, v2):
    #Suma dos vectores de coeficientes
    l = max(len(v1), len(v2))
    res = []
    for i in range(l):
        c1 = v1[i] if i < len(v1) else field.cero()
        c2 = v2[i] if i < len(v2) else field.cero()
        res.append(field.suma(c1, c2))
    return res

def _vec_sub(field, v1, v2):
    #Resta dos vectores de coeficientes
    l = max(len(v1), len(v2))
    res = []
    for i in range(l):
        c1 = v1[i] if i < len(v1) else field.cero()
        c2 = v2[i] if i < len(v2) else field.cero()
        res.append(field.suma(c1, field.inv_adit(c2)))
    return res

def _add_into(field, dest, src, shift):
    for i in range(len(src)):
        if i + shift < len(dest):
            dest[i+shift] = field.suma(dest[i+shift], src[i])

def _poly_inverse_newton(field, coeffs, n, mult_func_wrapper):
    #Caso base
    a0 = coeffs[0] if coeffs else field.cero()
    if field.es_cero(a0):
        raise ZeroDivisionError("El término constante es 0, no invertible como serie de potencias.")
    
    inv_a0 = field.inv_mult(a0)
    g = [inv_a0] #Polinomio inverso
    
    k = 1
    while k < n:
        target = min(2 * k, n)

        f_curr = coeffs[:target]
        
        #f * g
        fg = mult_func_wrapper(f_curr, g)        
        #2 - (f*g)
        dos = field.suma(field.uno(), field.uno())       
        #Resta: 2 - fg.
        tmp = []
        for i in range(target):
            val_fg = fg[i] if i < len(fg) else field.cero()
            if i == 0:
                val = field.suma(dos, field.inv_adit(val_fg))
            else:
                val = field.inv_adit(val_fg) # 0 - val_fg
            tmp.append(val)            
        #g = g * tmp
        g_new = mult_func_wrapper(g, tmp)
        g = g_new[:target]
        k = target
        
    return g

#Fp

def fp_x_mult_karatsuba(fpx, f, g):
    #Tuplas de coeficientes
    f_tup = fpx.conv_a_tuple(f)
    g_tup = fpx.conv_a_tuple(g)
    
    res_coeffs = _poly_mult_karatsuba_generic(fpx.fp, f_tup, g_tup)    
    #Polinomio
    return fpx.elem_de_tuple(tuple(res_coeffs))

#Añadir a la clase
cf.anillo_fp_x.mult_fast = fp_x_mult_karatsuba

def fp_toep_inf_vec(fp, n, a, b):
    res_coeffs = _poly_mult_karatsuba_generic(fp, list(a), list(b))
    
    #Truncar/Rellenar a longitud n
    out = []
    for i in range(n):
        val = res_coeffs[i] if i < len(res_coeffs) else fp.cero()
        out.append(val)
    return tuple(out)

def fp_toep_sup_vec(fp, n, a, b):    
    b_rev = list(b)[::-1]
    prod = _poly_mult_karatsuba_generic(fp, list(a), b_rev)
    
    res = []
    for i in range(n):
        idx = n - 1 - i
        val = prod[idx] if idx < len(prod) else fp.cero()
        res.append(val)
    
    return tuple(res)

def fp_toep_vec(fp, n, a, b):
    row = a[:n] 
    col = [a[0]] + list(a[n:]) # a0, a_{-1}, ...
    
    #T = L + U - Diag    
    y_sup = fp_toep_sup_vec(fp, n, row, b)
    y_inf = fp_toep_inf_vec(fp, n, col, b)
    
    #res = y_sup + y_inf - a[0]*b (porque la diagonal se sumó dos veces)
    diag = a[0]
    res = []
    for i in range(n):
        term = fp.suma(y_sup[i], y_inf[i])
        correction = fp.mult(diag, b[i])
        term = fp.suma(term, fp.inv_adit(correction))
        res.append(term)
        
    return tuple(res)

def fp_toep_inf_inv(fp, n, a):
    def wrapper_mult(x, y):
        return _poly_mult_karatsuba_generic(fp, x, y)
        
    inv_coeffs = _poly_inverse_newton(fp, list(a), n, wrapper_mult)
    
    #Asegurar longitud n
    res = []
    for i in range(n):
        val = inv_coeffs[i] if i < len(inv_coeffs) else fp.cero()
        res.append(val)
    return tuple(res)

def fp_toep_sup_inv(fp, n, a):    
    return fp_toep_inf_inv(fp, n, a)

def fp_x_divmod(fpx, f, g):
    #Algoritmo rápido usando Newton:    
    deg_f = fpx.grado(fpx.conv_a_tuple(f))
    deg_g = fpx.grado(fpx.conv_a_tuple(g))
    
    if fpx.es_cero(g):
        raise ZeroDivisionError("División por cero en Fp[x]")
    
    if deg_f < deg_g:
        return (fpx.cero(), f)
        
    k = deg_f - deg_g + 1
    
    #Coeficientes
    f_coeffs = list(fpx.conv_a_tuple(f))
    g_coeffs = list(fpx.conv_a_tuple(g))

    f_rev = f_coeffs[::-1]
    g_rev = g_coeffs[::-1]
    
    inv_g_rev = fp_toep_inf_inv(fpx.fp, k, g_rev)
    
    q_rev_full = _poly_mult_karatsuba_generic(fpx.fp, f_rev, list(inv_g_rev))
    q_rev = q_rev_full[:k]

    q_coeffs = q_rev[::-1]
    q = fpx.elem_de_tuple(tuple(q_coeffs))

    gq = fp_x_mult_karatsuba(fpx, g, q)
    r = fpx.suma(f, fpx.inv_adit(gq))
    
    return (q, r)

cf.anillo_fp_x.divmod_fast = fp_x_divmod

def fp_fft(fp, g, k, a):
    n = len(a)
    if n == 1:
        return a
    
    #Separamos pares e impares
    even = a[0::2]
    odd = a[1::2]
    
    g2 = fp.mult(g, g)
    
    #Recursión
    fft_even = fp_fft(fp, g2, k-1, even)
    fft_odd = fp_fft(fp, g2, k-1, odd)
    
    res = [fp.cero()] * n
    w = fp.uno()
    
    m = n // 2
    for i in range(m):
        term = fp.mult(w, fft_odd[i])
        val_even = fft_even[i]
        
        res[i] = fp.suma(val_even, term)
        res[i+m] = fp.suma(val_even, fp.inv_adit(term))
        
        w = fp.mult(w, g)
        
    return tuple(res)

def fp_ifft(fp, g, k, a):
    n = len(a)
    inv_n = fp.inv_mult(fp.elem_de_int(n))
    inv_g = fp.inv_mult(g)
    
    fft_res = fp_fft(fp, inv_g, k, a)
    
    res = [fp.mult(x, inv_n) for x in fft_res]
    return tuple(res)

#Fq

def fq_x_mult_karatsuba(fqx, f, g):
    f_tup = fqx.conv_a_tuple(f)
    g_tup = fqx.conv_a_tuple(g)
    res_coeffs = _poly_mult_karatsuba_generic(fqx.fq, f_tup, g_tup)
    return fqx.elem_de_tuple(tuple(res_coeffs))

cf.anillo_fq_x.mult_fast = fq_x_mult_karatsuba

def fq_toep_inf_vec(fq, n, a, b):
    res_coeffs = _poly_mult_karatsuba_generic(fq, list(a), list(b))
    out = []
    for i in range(n):
        val = res_coeffs[i] if i < len(res_coeffs) else fq.cero()
        out.append(val)
    return tuple(out)

def fq_toep_sup_vec(fq, n, a, b):
    b_rev = list(b)[::-1]
    prod = _poly_mult_karatsuba_generic(fq, list(a), b_rev)
    res = []
    for i in range(n):
        idx = n - 1 - i
        val = prod[idx] if idx < len(prod) else fq.cero()
        res.append(val)
    return tuple(res)

def fq_toep_vec(fq, n, a, b):
    row = a[:n] 
    col = [a[0]] + list(a[n:])
    y_sup = fq_toep_sup_vec(fq, n, row, b)
    y_inf = fq_toep_inf_vec(fq, n, col, b)
    diag = a[0]
    res = []
    for i in range(n):
        term = fq.suma(y_sup[i], y_inf[i])
        correction = fq.mult(diag, b[i])
        term = fq.suma(term, fq.inv_adit(correction))
        res.append(term)
    return tuple(res)

def fq_toep_inf_inv(fq, n, a):
    def wrapper_mult(x, y):
        return _poly_mult_karatsuba_generic(fq, x, y)
    inv_coeffs = _poly_inverse_newton(fq, list(a), n, wrapper_mult)
    res = []
    for i in range(n):
        val = inv_coeffs[i] if i < len(inv_coeffs) else fq.cero()
        res.append(val)
    return tuple(res)

def fq_toep_sup_inv(fq, n, a):
    return fq_toep_inf_inv(fq, n, a)

def fq_x_divmod(fqx, f, g):
    deg_f = fqx.grado(fqx.conv_a_tuple(f))
    deg_g = fqx.grado(fqx.conv_a_tuple(g))
    
    if fqx.es_cero(g):
        raise ZeroDivisionError("División por cero en Fq[x]")
    
    if deg_f < deg_g:
        return (fqx.cero(), f)
        
    k = deg_f - deg_g + 1
    f_coeffs = list(fqx.conv_a_tuple(f))
    g_coeffs = list(fqx.conv_a_tuple(g))
    
    f_rev = f_coeffs[::-1]
    g_rev = g_coeffs[::-1]
    
    inv_g_rev = fq_toep_inf_inv(fqx.fq, k, g_rev)
    
    q_rev_full = _poly_mult_karatsuba_generic(fqx.fq, f_rev, list(inv_g_rev))
    q_rev = q_rev_full[:k]
    q_coeffs = q_rev[::-1]
    q = fqx.elem_de_tuple(tuple(q_coeffs))
    
    gq = fq_x_mult_karatsuba(fqx, g, q)
    r = fqx.suma(f, fqx.inv_adit(gq))
    return (q, r)

cf.anillo_fq_x.divmod_fast = fq_x_divmod

def fq_fft(fq, g, k, a):
    n = len(a)
    if n == 1:
        return a
    even = a[0::2]
    odd = a[1::2]
    g2 = fq.mult(g, g)
    fft_even = fq_fft(fq, g2, k-1, even)
    fft_odd = fq_fft(fq, g2, k-1, odd)
    res = [fq.cero()] * n
    w = fq.uno()
    m = n // 2
    for i in range(m):
        term = fq.mult(w, fft_odd[i])
        val_even = fft_even[i]
        res[i] = fq.suma(val_even, term)
        res[i+m] = fq.suma(val_even, fq.inv_adit(term))
        w = fq.mult(w, g)
    return tuple(res)

def fq_ifft(fq, g, k, a):
    n = len(a)
    inv_n = fq.inv_mult(fq.elem_de_int(n))
    inv_g = fq.inv_mult(g)
    fft_res = fq_fft(fq, inv_g, k, a)
    res = [fq.mult(x, inv_n) for x in fft_res]
    return tuple(res)