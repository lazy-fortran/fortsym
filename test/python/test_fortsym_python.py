import gc
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from fractions import Fraction

import fortsym


class NativePackageTest(unittest.TestCase):
    def test_typed_geometry_metadata_facade(self):
        signature = fortsym.Signature((-1, 1, 1))
        orientation = fortsym.Orientation(-1)
        self.assertTrue(signature.is_lorentzian)
        self.assertEqual((signature.positive_count, signature.negative_count), (2, 1))
        self.assertEqual(int(orientation), -1)
        with fortsym.Arena() as arena:
            x, y, z = [arena.symbol(name) for name in ("meta_x", "meta_y", "meta_z")]
            metric = fortsym.Chart((x, y, z), (x, y, z)).metric_owner(
                ((-1, 0, 0), (0, 1, 0), (0, 0, 1)),
                signature=signature, orientation=orientation,
            )
            self.assertEqual(metric.signature_type.values, (-1, 1, 1))
            self.assertEqual(metric.orientation_type.value, -1)
            time = arena.symbol("meta_t")
            spacetime = fortsym.SpacetimeMetric(
                (time, x, y, z),
                ((-1, 0, 0, 0), (0, 1, 0, 0),
                 (0, 0, 1, 0), (0, 0, 0, 1)),
                signature=fortsym.Signature((-1, 1, 1, 1)),
                orientation=orientation,
            )
            self.assertEqual(spacetime.signature_type.negative_count, 1)
            self.assertEqual(spacetime.orientation_type.value, -1)

    def test_runtime_spacetime_tensor_variance_and_density(self):
        with fortsym.Arena() as arena:
            t, x, y, z = [arena.symbol(name)
                          for name in ("tensor_t", "tensor_x", "tensor_y", "tensor_z")]
            metric = fortsym.SpacetimeMetric(
                (t, x, y, z),
                ((2, 1, 0, 0), (1, 1, 0, 0),
                 (0, 0, 0, 0), (0, 0, 0, 0)),
                dimension=2,
                signature=(1, 1, 1, 1),
            )
            volume = metric.volume()
            reversed_volume = metric.volume(-1)
            self.assertEqual(volume.degree, 2)
            self.assertEqual(volume[3].simplify(), 1)
            self.assertEqual(reversed_volume[3].simplify(), -1)
            two_form = metric.two_form((t, 0, 0, 0, 0, 0))
            two_tensor = two_form.to_tensor()
            self.assertEqual(two_tensor.rank, 2)
            with self.assertRaises(TypeError):
                two_tensor[:2]
            self.assertEqual(two_tensor.variance, (-1, -1))
            self.assertEqual(two_tensor.symmetry(0, 1), fortsym.ANTISYMMETRIC)
            self.assertEqual((two_tensor[0, 1] - t).simplify(), 0)
            self.assertEqual((two_tensor[1, 0] + t).simplify(), 0)
            round_form = two_tensor.to_form()
            self.assertEqual((round_form[3] - t).simplify(), 0)
            density_two_tensor = two_tensor.density(1)
            with self.assertRaises(fortsym.FortSymError):
                density_two_tensor.to_form()
            upper = metric.vector((t, x, 0, 0))
            self.assertEqual(
                tuple(str(value) for value in upper[:2]),
                ("tensor_t", "tensor_x"),
            )
            lower = upper.lower()
            roundtrip = lower.raise_()
            self.assertEqual(lower.variance, (-1,))
            self.assertEqual(roundtrip.variance, (1,))
            self.assertEqual((roundtrip[0] - t).simplify(), 0)
            self.assertEqual((roundtrip[1] - x).simplify(), 0)
            self.assertEqual(metric.covariant().variance, (-1, -1))
            self.assertEqual(metric.covariant().symmetry(0, 1), fortsym.SYMMETRIC)
            inverse = metric.contravariant()
            self.assertEqual(inverse.variance, (1, 1))
            self.assertEqual(inverse.symmetry(0, 1), fortsym.SYMMETRIC)
            self.assertEqual(inverse[0, 1].simplify(), -1)
            declared = metric.covariant().declare_symmetry(0, 1, fortsym.SYMMETRIC)
            self.assertEqual(declared.symmetries, ((0, 1, fortsym.SYMMETRIC),))
            zero = arena.integer(0)
            false_components = [zero] * (fortsym.SPACETIME_DIM ** 2)
            false_components[0] = arena.integer(1)
            false_components[1] = arena.integer(2)
            false_components[4] = arena.integer(3)
            false_components[5] = arena.integer(4)
            false_tensor = fortsym.SpacetimeTensor(
                metric, false_components, (4, 4), variance=(-1, -1)
            )
            with self.assertRaises(fortsym.FortSymError):
                false_tensor.declare_symmetry(0, 1, fortsym.SYMMETRIC)
            symmetric_projection = false_tensor.symmetrize(0, 1)
            antisymmetric_projection = false_tensor.antisymmetrize(0, 1)
            self.assertEqual(
                symmetric_projection.symmetry(0, 1), fortsym.SYMMETRIC
            )
            self.assertEqual(
                (symmetric_projection[0, 1] - arena.rational(5, 2)).simplify(), 0
            )
            self.assertEqual(
                antisymmetric_projection.symmetry(0, 1), fortsym.ANTISYMMETRIC
            )
            self.assertEqual(
                (antisymmetric_projection[0, 1] - arena.rational(1, 2)).simplify(), 0
            )
            density = upper.density(metric.sqrtg())
            self.assertEqual(density.density_weight, 1)
            self.assertEqual((density[0] - metric.sqrtg()*upper[0]).simplify(), 0)
            product = upper.product(lower)
            self.assertEqual(product.variance, (1, -1))
            contracted = product.contract(0, 1)
            self.assertEqual(contracted.rank, 0)
            self.assertEqual(
                (contracted[()] - (2*t**2 + 2*t*x + x**2)).simplify(), 0
            )
            spacetime_space = fortsym.IndexType(
                "spacetime", 2, fortsym.INDEX_SPACETIME
            )
            upper_i = spacetime_space.index(0, "upper", "i", dummy=True)
            lower_i = spacetime_space.index(1, "lower", "i", dummy=True)
            lower_j = spacetime_space.index(1, "lower", "j", dummy=True)
            self.assertEqual(
                (product.contract(upper_i, lower_i)[()] - contracted[()]).simplify(),
                0,
            )
            with self.assertRaises(ValueError):
                product.contract(upper_i, lower_j)
            permuted = product.permute((1, 0))
            self.assertEqual(permuted.variance, (-1, 1))
            self.assertEqual((permuted[0, 1] - product[1, 0]).simplify(), 0)
            self.assertEqual(permuted[2, 0].simplify(), 0)
            self.assertEqual(
                density.product(lower).density_weight, 1
            )
            exp_2t = arena.function("exp", (2*t,))
            exp_t = arena.function("exp", (t,))
            curved = fortsym.SpacetimeMetric(
                (t, x, y, z),
                ((1, 0, 0, 0), (0, exp_2t, 0, 0),
                 (0, 0, 0, 0), (0, 0, 0, 0)),
                dimension=2,
                signature=(1, 1, 1, 1),
            )
            curved_vector = curved.vector((0, 1, 0, 0))
            derivative = curved_vector.covariant_diff()
            self.assertEqual(derivative.variance, (1, -1))
            self.assertEqual((derivative[1, 0] - 1).simplify(), 0)
            self.assertEqual((derivative[0, 1] + exp_2t).simplify(), 0)
            self.assertEqual(derivative[1, 1].simplify(), 0)
            metric_derivative = curved.covariant().covariant_diff()
            self.assertEqual(metric_derivative.symmetry(0, 1), fortsym.SYMMETRIC)
            self.assertEqual(metric_derivative[1, 1, 0].simplify(), 0)
            killing = curved.killing(curved_vector)
            self.assertEqual(killing[1, 1].simplify(), 0)
            dilation = curved.vector((t, 0, 0, 0))
            lie_metric = curved.lie(dilation, curved.covariant())
            self.assertEqual((lie_metric[0, 0] - 2).simplify(), 0)
            self.assertEqual(
                (lie_metric[1, 1] - 2*t*exp_2t).simplify(), 0
            )
            self.assertEqual(
                (curved.lie(dilation, curved.scalar(t))[()] - t).simplify(), 0
            )
            density_scalar = curved.scalar(1, density_weight=1)
            self.assertEqual(
                curved.lie(dilation, density_scalar)[()].simplify(), 1
            )
            self.assertEqual(
                curved_vector.covariant_divergence()[()].simplify(), 0
            )
            self.assertEqual(
                (dilation.covariant_divergence()[()] - (1 + t)).simplify(), 0
            )
            density_vector = curved.vector((t, 0, 0, 0), density_weight=1)
            self.assertEqual(
                density_vector.divergence()[()].simplify(), 1
            )
            self.assertEqual(
                curved.contravariant().covariant_divergence()[1].simplify(), 0
            )
            curved_density = curved.vector((0, exp_t, 0, 0), density_weight=1)
            density_derivative = curved_density.covariant_diff()
            self.assertEqual(
                (density_derivative[1, 0] - exp_t).simplify(), 0
            )

            # Rank five is the runtime ceiling and is needed for a covariant
            # derivative of a rank-four curvature-like tensor.
            zero = arena.integer(0)
            rank_four_components = [zero] * (fortsym.SPACETIME_DIM ** 4)
            rank_four_components[0] = t
            rank_four = fortsym.SpacetimeTensor(
                metric, rank_four_components, (4, 4, 4, 4),
                variance=(1, -1, 1, -1),
            )
            rank_five = rank_four.covariant_diff()
            self.assertEqual(rank_five.rank, 5)
            self.assertEqual((rank_five[0, 0, 0, 0, 0] - 1).simplify(), 0)

            # The fixed chart owner supports every input valence below its
            # rank-five ceiling.  Cartesian coordinates isolate the partial
            # derivative from connection terms.
            cartesian_zero = arena.integer(0)
            cartesian = fortsym.Chart((x, y, z), (x, y, z))
            rank_four_components = [cartesian_zero] * (3 ** 4)
            rank_four_components[0] = x
            rank_four = fortsym.Tensor(
                cartesian, rank_four_components, (1, -1, 1, -1)
            )
            rank_five = rank_four.covariant_diff()
            self.assertEqual(rank_five.rank, 5)
            self.assertEqual(
                (rank_five[0, 0, 0, 0, 0] - 1).simplify(), 0
            )

    def test_native_construction_and_transformations(self):
        with fortsym.Arena() as arena:
            x = arena.symbol("x")
            y = arena.symbol("y")
            expression = (x + 1) * y
            self.assertEqual(str(expression), "y*(x + 1)")
            self.assertEqual(str(((x + 1) ** 2).expand()), "x**2 + 2*x + 1")
            self.assertEqual(str(((x + 1) ** 2).expand().factor()), "(x + 1)**2")
            self.assertEqual(str(x.diff(x)), "1")
            self.assertEqual(expression.subs(x, 2), y * 3)
            self.assertEqual(((x + 1) ** 2).subs(x, 2), 9)
            self.assertEqual(expression.arity, 2)
            self.assertEqual(x.node_count, 1)
            self.assertEqual(expression.node_count, 5)

        # Expression ownership keeps native inspection valid after close().
        arena = fortsym.Arena()
        x = arena.symbol("x")
        arena.close()
        self.assertEqual(str(x), "x")
        with self.assertRaisesRegex(fortsym.FortSymError, "arena failed"):
            x + 1
        x.close()
        gc.collect()

    def _kernel_case(self, arena):
        names = ("k", "n", "iota", "sigma", "m_p", "n_p", "z", "d", "kk")
        k, n, iota, sigma, mp, np_, z, d, kk = [arena.symbol(v) for v in names]
        x = k*iota + n
        outputs = {
            "torque": -(mp*iota + np_)*x/(x**2 + sigma**2),
            "u": (2 - z)*(-d - kk),
            "v": -z*d + (2 - 3*z)*kk,
            "w": x**-2 + arena.rational(3, 7)*z**3 - 1,
        }
        point = dict(zip(names, (Fraction(3, 7), Fraction(-5, 3), Fraction(2, 9),
                                 Fraction(1, 4), Fraction(4, 1), Fraction(-7, 5),
                                 Fraction(5, 2), Fraction(1, 3), Fraction(-2, 11))))
        symbols = [arena.symbol(v) for v in names]
        values = [arena.rational(point[v].numerator, point[v].denominator)
                  for v in names]
        exact = {name: Fraction(expression._subs_many(symbols, values).exact_text)
                 for name, expression in outputs.items()}
        return names, outputs, point, exact

    def test_emit_kernel_fortran_and_cuda(self):
        with fortsym.Arena() as arena:
            names, outputs, _, _ = self._kernel_case(arena)
            source = fortsym.emit_kernel("torque_leaf", names, outputs,
                                         generator="test_fortsym_python")
            self.assertIn("subroutine torque_leaf(k, n, iota, sigma, m_p, n_p, "
                          "z, d, kk, torque, u, v, w)", source)
            self.assertIn("Generator: test_fortsym_python", source)
            self.assertIn("end subroutine torque_leaf", source)
            cuda = fortsym.emit_kernel("torque_leaf", names, outputs,
                                       target="cuda")
            self.assertIn("__device__", cuda)
            self.assertIn("double* torque", cuda)

    def _python_kernel_case(self):
        import fortsym.sympy as sp

        symbols = sp.symbols("k n iota sigma m_p n_p z d kk S")
        k, n, iota, sigma, mp, np_, z, d, kk, S = symbols
        x = k*iota + n
        outputs = {
            "a": sp.I*x,
            "gauge_weight": sp.I*x/(x**2 + sigma**2),
            "torque": -(mp*iota + np_)*x/(x**2 + sigma**2),
            "u": (2 - z)*(-d - kk),
            "v": -z*d + (2 - 3*z)*kk,
            "w": 2*(1 - z)*S,
        }
        source = fortsym.emit_kernel("kernel", symbols, outputs, target="python",
                                     generator="test_fortsym_python")
        self.assertIn("def kernel(k, n, iota, sigma, m_p, n_p, z, d, kk, S):", source)
        self.assertIn("1j", source)
        namespace = {}
        exec(compile(source, "kernel.py", "exec"), namespace)
        kernel = namespace["kernel"]
        points = [
            [Fraction(3, 7), Fraction(-5, 3), Fraction(2, 9), Fraction(1, 4),
             Fraction(4), Fraction(-7, 5), Fraction(5, 2), Fraction(1, 3),
             Fraction(-2, 11), Fraction(9, 8)],
            [Fraction(-1, 2), Fraction(7, 3), Fraction(-3, 5), Fraction(2),
             Fraction(1, 9), Fraction(5, 4), Fraction(-4, 3), Fraction(6, 7),
             Fraction(3, 10), Fraction(-5, 6)],
        ]

        def exact(expression, point):
            values = {symbol: sp.Rational(value.numerator, value.denominator)
                      for symbol, value in zip(symbols, point)}
            value = sp.subs(expression, values)
            parts = [Fraction(sp.simplify(part(value)).exact_text)
                     for part in (sp.re, sp.im)]
            return complex(*parts)

        return kernel, outputs, points, exact

    def test_emit_kernel_python_matches_exact_complex_value(self):
        kernel, outputs, points, exact = self._python_kernel_case()
        for point in points:
            got = kernel(*[float(value) for value in point])
            self.assertEqual(len(got), len(outputs))
            for (name, expression), value in zip(outputs.items(), got):
                want = exact(expression, point)
                self.assertLessEqual(abs(complex(value) - want), 1e-14*abs(want),
                                     name)
        self.assertIsInstance(got[1], complex)

    def test_emit_kernel_python_broadcasts_numpy_arrays(self):
        try:
            import numpy
        except ModuleNotFoundError:
            self.skipTest("NumPy is not installed")
        kernel, outputs, points, exact = self._python_kernel_case()
        columns = numpy.array([[float(value) for value in point]
                               for point in points]).T
        got = kernel(*columns)
        for (name, expression), value in zip(outputs.items(), got):
            want = numpy.array([exact(expression, point) for point in points])
            self.assertEqual(numpy.shape(value), (len(points),), name)
            self.assertTrue(numpy.allclose(value, want, rtol=1e-14, atol=0.0), name)
        scalars = [float(value) for value in points[0]]
        single = kernel(*scalars[:6], numpy.linspace(-1.0, 1.0, 5), *scalars[7:])
        self.assertEqual(numpy.shape(single[4]), (5,))

    def test_emit_kernel_refusals(self):
        with fortsym.Arena() as arena:
            x = arena.symbol("x")
            imaginary = arena.constant("I")*x/(x**2 + 1)
            with self.assertRaisesRegex(fortsym.FortSymError,
                                        "unsupported Fortran constant"):
                fortsym.emit_kernel("c", ["x"], {"out": imaginary})
            with self.assertRaisesRegex(fortsym.FortSymError,
                                        "not an input argument: x"):
                fortsym.emit_kernel("missing", [], {"out": x + 1})
            with self.assertRaisesRegex(fortsym.FortSymError,
                                        "unsupported CUDA constant"):
                fortsym.emit_kernel("c", ["x"], {"out": imaginary}, target="cuda")
            with self.assertRaisesRegex(fortsym.FortSymError,
                                        "not provided by FortGen"):
                fortsym.emit_kernel("f", ["x"], {"out": x}, target="c")
            with self.assertRaisesRegex(fortsym.FortSymError,
                                        "reserved in Python: lambda"):
                fortsym.emit_kernel("f", ["lambda"],
                                    {"out": arena.symbol("lambda")},
                                    target="python")
            with self.assertRaises(ValueError):
                fortsym.emit_kernel("f", ["x"], {})

    def test_emitted_warp_values_and_tape_gradient(self):
        try:
            import numpy as np
            import warp as wp
        except ModuleNotFoundError:
            self.skipTest("warp is not installed")
        wp.config.quiet = True
        for gradient in (False, True):
            with self.subTest(gradient=gradient):
                self._check_warp(gradient)

    def _check_warp(self, gradient):
        import warp as wp
        import importlib.util

        with fortsym.Arena() as arena:
            names, outputs, point, exact = self._kernel_case(arena)
            source = fortsym.emit_kernel("torque_leaf", names, outputs,
                                         target="warp", gradient=gradient)
            symbols = [arena.symbol(v) for v in names]
            values = [arena.rational(point[v].numerator, point[v].denominator)
                      for v in names]
            # d(torque)/d(input), exact at the same rational point.
            exact_grad = [Fraction(outputs["torque"].diff(x)
                                   ._subs_many(symbols, values).exact_text)
                          for x in symbols]
        self.assertEqual("@wp.func_grad(torque_leaf)" in source, gradient)
        arguments = ", ".join(f"a[{j}]" for j in range(len(names)))
        # Warp reads kernel source with inspect, so the module is a file.
        driver = (f"\n\n@wp.kernel\n"
                  f"def run(a: wp.array(dtype=wp.float64), "
                  f"out: wp.array(dtype=wp.float64)):\n"
                  f"    torque, u, v, w = torque_leaf({arguments})\n"
                  f"    out[0] = torque\n    out[1] = u\n"
                  f"    out[2] = v\n    out[3] = w\n")
        module_name = f"torque_warp_{int(gradient)}"
        with tempfile.TemporaryDirectory(
                dir=os.environ.get("FORTSYM_TEST_WORK")) as work:
            path = os.path.join(work, module_name + ".py")
            with open(path, "w") as handle:
                handle.write(source + driver)
            spec = importlib.util.spec_from_file_location(module_name, path)
            module = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(module)
            inputs = wp.array([float(point[v]) for v in names], dtype=wp.float64,
                              requires_grad=True)
            out = wp.zeros(4, dtype=wp.float64, requires_grad=True)
            with wp.Tape() as tape:
                wp.launch(module.run, dim=1, inputs=[inputs], outputs=[out])
            tape.backward(grads={out: wp.array([1.0, 0.0, 0.0, 0.0],
                                               dtype=wp.float64)})
            got = out.numpy()
            got_grad = inputs.grad.numpy()
        for index, name in enumerate(("torque", "u", "v", "w")):
            want = float(exact[name])
            self.assertLessEqual(abs(got[index] - want),
                                 64*2.0**-52*max(1.0, abs(want)), name)
        for name, got_d, want in zip(names, got_grad, exact_grad):
            self.assertLessEqual(abs(got_d - float(want)),
                                 64*2.0**-52*max(1.0, abs(float(want))), name)

    def _exact_gradient(self, arena, names, outputs, point):
        symbols = [arena.symbol(v) for v in names]
        values = [arena.rational(point[v].numerator, point[v].denominator)
                  for v in names]
        return [Fraction(outputs["torque"].diff(x)._subs_many(symbols, values).exact_text)
                for x in symbols]

    def _close(self, got, want, label):
        self.assertLessEqual(abs(float(got) - float(want)),
                             64*2.0**-52*max(1.0, abs(float(want))), label)

    def test_emitted_jax_values_and_gradient(self):
        try:
            import jax
        except ModuleNotFoundError:
            self.skipTest("jax is not installed")
        jax.config.update("jax_enable_x64", True)
        for gradient in (False, True):
            with self.subTest(gradient=gradient), fortsym.Arena() as arena:
                names, outputs, point, exact = self._kernel_case(arena)
                source = fortsym.emit_kernel("torque_leaf", names, outputs,
                                             target="jax", gradient=gradient)
                want = self._exact_gradient(arena, names, outputs, point)
                self.assertEqual("@jax.custom_vjp" in source, gradient)
                namespace = {}
                exec(compile(source, "torque_jax.py", "exec"), namespace)
                leaf = namespace["torque_leaf"]
                args = [float(point[v]) for v in names]
                got = leaf(*args)
                for index, name in enumerate(("torque", "u", "v", "w")):
                    self._close(got[index], exact[name], name)
                grads = jax.grad(lambda *a: leaf(*a)[0],
                                 argnums=tuple(range(len(names))))(*args)
                for name, g, w in zip(names, grads, want):
                    self._close(g, w, name)

    def test_emitted_torch_values_and_gradient(self):
        try:
            import torch
        except ModuleNotFoundError:
            self.skipTest("torch is not installed")
        for gradient in (False, True):
            with self.subTest(gradient=gradient), fortsym.Arena() as arena:
                names, outputs, point, exact = self._kernel_case(arena)
                source = fortsym.emit_kernel("torque_leaf", names, outputs,
                                             target="torch", gradient=gradient)
                want = self._exact_gradient(arena, names, outputs, point)
                self.assertEqual("torch.autograd.Function" in source, gradient)
                namespace = {}
                exec(compile(source, "torque_torch.py", "exec"), namespace)
                args = [torch.tensor(float(point[v]), dtype=torch.float64,
                                     requires_grad=True) for v in names]
                got = namespace["torque_leaf"](*args)
                got[0].backward()
                for index, name in enumerate(("torque", "u", "v", "w")):
                    self._close(got[index].detach(), exact[name], name)
                for name, a, w in zip(names, args, want):
                    # Autograd leaves no gradient on inputs the torque ignores.
                    self._close(0.0 if a.grad is None else a.grad, w, name)

    def test_emitted_fortad_rule_matches_exact_derivative(self):
        compiler = os.environ.get("FORTSYM_TEST_FC") or shutil.which("gfortran")
        if not compiler:
            self.skipTest("no Fortran compiler")
        with fortsym.Arena() as arena:
            names, outputs, point, _ = self._kernel_case(arena)
            single = {"torque": outputs["torque"]}
            source = fortsym.emit_kernel("torque_leaf", names, single,
                                         target="fortad-rule")
            want = self._exact_gradient(arena, names, outputs, point)
        # A rule longer than a source line comes in shell pieces !'...'\.
        rule = "".join(line[2:line.rindex("'")] for line in source.splitlines()
                       if line.startswith("!'"))
        self.assertTrue(rule.startswith("torque_leaf:in,in,in,in,in,in,in,in,in,out:"
                                        "call torque_leaf_jvp("), rule)
        values = ", ".join(f"{p.numerator}.0d0/{p.denominator}.0d0"
                           for p in (point[v] for v in names))
        tangent = ", ".join("1.0d0" if i == 0 else "0.0d0" for i in range(len(names)))
        driver = (
            "program driver\n    implicit none\n"
            f"    real(8) :: x({len(names)}), t, g({len(names)})\n"
            "    external :: torque_leaf_jvp, torque_leaf_adjoint\n"
            f"    x = [{values}]\n    g = 1.0d0\n"
            f"    call torque_leaf_jvp({', '.join(f'x({i + 1})' for i in range(len(names)))}, "
            f"{tangent}, t)\n"
            f"    call torque_leaf_adjoint({', '.join(f'x({i + 1})' for i in range(len(names)))}, "
            f"1.0d0, {', '.join(f'g({i + 1})' for i in range(len(names)))})\n"
            "    print '(es25.17)', t\n    print '(es25.17)', g\nend program driver\n")
        with tempfile.TemporaryDirectory(
                dir=os.environ.get("FORTSYM_TEST_WORK")) as work:
            with open(os.path.join(work, "rule.f90"), "w") as handle:
                handle.write(source)
            with open(os.path.join(work, "driver.f90"), "w") as handle:
                handle.write(driver)
            subprocess.run([compiler, "-O2", "-ffree-line-length-none", "rule.f90",
                            "driver.f90", "-o", "run"], cwd=work, check=True)
            numbers = [float(v) for v in subprocess.check_output(
                [os.path.join(work, "run")], text=True).split()]
        self._close(numbers[0], want[0], "tangent along k")
        # The adjoint adds the gradient to the starting value 1.
        for name, got, w in zip(names, numbers[1:], want):
            self._close(got - 1.0, w, name)

    def test_emitted_fortran_matches_exact_value(self):
        compiler = os.environ.get("FORTSYM_TEST_FC") or shutil.which("gfortran")
        if not compiler:
            self.skipTest("no Fortran compiler")
        with fortsym.Arena() as arena:
            names, outputs, point, exact = self._kernel_case(arena)
            source = fortsym.emit_kernel("torque_leaf", names, outputs)
        literals = "".join(
            f"    inputs({index}) = {value.numerator}.0_real64/"
            f"{value.denominator}.0_real64\n"
            for index, value in enumerate((point[name] for name in names), 1))
        driver = (
            "program driver\n"
            "    use, intrinsic :: iso_fortran_env, only: real64\n"
            "    implicit none\n"
            "    real(real64) :: inputs(9), results(4)\n"
            f"{literals}"
            "    call torque_leaf(inputs(1), inputs(2), inputs(3), inputs(4), &\n"
            "        inputs(5), inputs(6), inputs(7), inputs(8), inputs(9), &\n"
            "        results(1), results(2), results(3), results(4))\n"
            "    print '(4es26.17)', results\n"
            "end program driver\n")
        with tempfile.TemporaryDirectory(
                dir=os.environ.get("FORTSYM_TEST_WORK")) as work:
            with open(os.path.join(work, "kernel.f90"), "w") as handle:
                handle.write(source)
            with open(os.path.join(work, "driver.f90"), "w") as handle:
                handle.write(driver)
            program = os.path.join(work, "driver")
            subprocess.run([compiler, "-std=f2018", "-Wall", "-Werror",
                            "-o", program, "kernel.f90", "driver.f90"],
                           cwd=work, check=True)
            printed = subprocess.run([program], check=True, capture_output=True,
                                     text=True).stdout.split()
        for name, text in zip(outputs, printed):
            want = float(exact[name])
            self.assertLessEqual(abs(float(text) - want), 1e-13*abs(want), name)

    def test_public_constructors_do_not_need_sympy(self):
        x, y = fortsym.symbols("x y")
        self.assertEqual(str(x + y), "x + y")
        self.assertEqual(str(fortsym.Rational(2, 3)), "2/3")
        self.assertEqual(fortsym.Integer(2**100).exact_text, str(2**100))
        self.assertEqual(str(fortsym.Symbol("z") + Fraction(1, 3)), "z + 1/3")
        huge_fraction = Fraction(2**100 + 1, 3**100)
        self.assertEqual(
            fortsym.Rational(huge_fraction.numerator, huge_fraction.denominator).exact_text,
            f"{huge_fraction.numerator}/{huge_fraction.denominator}",
        )
        result = subprocess.run(
            [
                sys.executable,
                "-c",
                "import sys; import fortsym; "
                "assert 'sympy' not in sys.modules",
            ],
            check=False,
        )
        self.assertEqual(result.returncode, 0)

    def test_foreign_arena_is_rejected(self):
        left = fortsym.Arena()
        right = fortsym.Arena()
        try:
            with self.assertRaises(ValueError):
                left.symbol("x") + right.symbol("y")
        finally:
            left.close()
            right.close()

    def test_native_chart_frontend_uses_geometry_owner(self):
        with fortsym.Arena() as arena:
            z, r, phi, mode = [arena.symbol(name)
                                for name in ("Z", "R", "phi", "n")]
            cos_phi = arena.function("cos", (phi,))
            sin_phi = arena.function("sin", (phi,))
            chart = fortsym.Chart(
                (z, r, phi), (r*cos_phi, r*sin_phi, z)
            )
            a1 = arena.function("A1", (z, r))
            a2 = arena.function("A2", (z, r))
            potential = (a1, a2, arena.integer(0))

            density = chart.b_fourier_density(potential, mode)
            expected_1 = (-arena.constant("i")*mode*a2).simplify()
            expected_2 = (arena.constant("i")*mode*a1).simplify()
            expected_3 = (a2.diff(z) - a1.diff(r)).simplify()
            self.assertEqual(density[0].simplify(), expected_1)
            self.assertEqual(density[1].simplify(), expected_2)
            self.assertEqual(density[2].simplify(), expected_3)
            self.assertEqual(len(chart.b_cov(chart.b_fourier(potential, mode))), 3)

            with self.assertRaises(ValueError):
                fortsym.Chart((z, r), (r, z))

    def test_native_flux_surface_owner(self):
        with fortsym.Arena() as arena:
            psi, theta, phi = [arena.symbol(name)
                               for name in ("surface_psi", "surface_theta",
                                            "surface_phi")]
            chart = fortsym.Chart((psi, theta, phi), (psi, theta, phi))
            surface = chart.flux_surface(1)
            self.assertEqual(surface.label, psi)
            self.assertEqual(surface.angle_indices, (2, 3))
            self.assertEqual(surface.measure().simplify(), 1)
            scalar = 1 + arena.function("sin", (theta,)) + \
                arena.function("cos", (phi,))
            self.assertEqual(surface.average(scalar).simplify(), 1)

    def test_native_magnetic_chart_owner(self):
        with fortsym.Arena() as arena:
            psi, theta, phi = [arena.symbol(name)
                               for name in ("magnetic_psi", "magnetic_theta",
                                            "magnetic_phi")]
            zero = arena.integer(0)
            chart = fortsym.Chart((psi, theta, phi), (psi, theta, phi))
            owner = chart.magnetic_chart((zero, psi, zero), label_index=1)
            self.assertIsInstance(owner, fortsym.MagneticChart)
            self.assertEqual(owner.label, psi)
            self.assertEqual(owner.upper.variance, (1,))
            self.assertEqual(owner.lower.variance, (-1,))
            self.assertEqual(owner.density.density_weight, 1)
            self.assertEqual(owner.upper[2].simplify(), 1)
            self.assertEqual(owner.divergence().simplify(), 0)
            self.assertEqual(owner.field_line_derivative(psi).simplify(), 0)
            self.assertEqual(owner.potential_form().degree, 1)
            flux_form = owner.flux_form()
            self.assertEqual(flux_form.degree, 2)
            self.assertEqual(flux_form[3].simplify(), 1)
            self.assertTrue(flux_form.is_closed)

    def test_native_magnetic_form_dual_views(self):
        with fortsym.Arena() as arena:
            u, v, w = [arena.symbol(name)
                       for name in ("dual_u", "dual_v", "dual_w")]
            chart = fortsym.Chart((u, v, w), (u + v, v, w))
            potential = (v*w, u**2, v + w**2)
            upper = chart.curl(potential)
            beta = chart.one_form(potential).d()
            forward = chart.b_flux_form(upper)
            upper_tensor = chart.vector(upper)
            upper_flux = upper_tensor.b_flux()
            self.assertEqual(forward.degree, 2)
            for mask in (3, 5, 6):
                self.assertEqual((forward[mask] - beta[mask]).simplify(), 0)
            self.assertEqual(
                tuple(value.simplify() for value in upper_flux.components),
                tuple(value.simplify() for value in forward.components),
            )
            recovered = beta.b_con()
            density = beta.b_density()
            self.assertEqual(recovered.variance, (1,))
            self.assertEqual(density.variance, (1,))
            self.assertEqual(density.density_weight, 1)
            for index in range(3):
                self.assertEqual((recovered[index] - upper[index]).simplify(), 0)
                self.assertEqual(
                    (density[index] - chart.b_density(upper)[index]).simplify(), 0
                )
            reversed_beta = chart.volume(-1).interior(upper)
            reversed_density = reversed_beta.b_density(-1)
            for index in range(3):
                self.assertEqual(
                    (reversed_density[index] - density[index]).simplify(), 0
                )

    def test_native_tensor_and_connection_frontend(self):
        with fortsym.Arena() as arena:
            z, r, phi = [arena.symbol(name)
                         for name in ("Z", "R", "phi")]
            chart = fortsym.Chart((z, r, phi), (z, z*r, phi))

            metric = chart.metric_covariant()
            self.assertEqual((metric.rank, metric.variance), (2, (-1, -1)))
            self.assertEqual(metric[0, 0].simplify(), (r**2 + 1).simplify())

            christoffel = chart.christoffel()
            self.assertEqual(
                christoffel[1, 0, 1].simplify(),
                (1/z).simplify(),
            )

            # The temporary scalar tensor borrows r; destroying it must not
            # invalidate the chart coordinates used by later operations.
            gradient = chart.scalar(r).covariant_diff()
            self.assertEqual(gradient.variance, (-1,))
            self.assertEqual(gradient[1].simplify(), 1)

            metric_derivative = metric.covariant_diff()
            self.assertEqual(metric_derivative.rank, 3)
            self.assertEqual(metric_derivative[0, 1, 1].simplify(), 0)

            density_vector = chart.vector((z, r, phi), density_weight=1)
            density_divergence = density_vector.covariant_divergence()
            self.assertEqual(density_divergence.rank, 0)
            self.assertEqual(
                density_divergence.component().simplify(),
                chart.div_density((z, r, phi)).simplify(),
            )

            cartesian = fortsym.Chart(
                (z, r, phi), (z, r, phi)
            )
            self.assertEqual(cartesian.scalar_curvature().simplify(), 0)
            self.assertEqual(cartesian.riemann()[0, 0, 0, 0].simplify(), 0)
            bianchi = cartesian.first_bianchi_residual()
            self.assertEqual(bianchi[0, 1, 0, 1].simplify(), 0)
            second_bianchi = cartesian.second_bianchi_residual()
            self.assertEqual(second_bianchi[0, 1, 0, 1, 2].simplify(), 0)

            rho, theta, zeta = [arena.symbol(name)
                                for name in ("rho", "theta", "zeta")]
            parameter = arena.symbol("lambda")
            radius = arena.symbol("R0")
            cylindrical = fortsym.Chart(
                (rho, theta, zeta),
                (rho*arena.function("cos", (theta,)),
                 rho*arena.function("sin", (theta,)), zeta),
            )
            residual = cylindrical.geodesic_residual(
                (radius, parameter, 0), parameter
            )
            self.assertEqual((residual[0] + radius).simplify(), 0)
            self.assertEqual(residual[1].simplify(), 0)
            self.assertEqual(residual[2].simplify(), 0)

    def test_native_differential_form_frontend(self):
        with fortsym.Arena() as arena:
            x, y, z = [arena.symbol(name) for name in ("form_x", "form_y", "form_z")]
            chart = fortsym.Chart((x, y, z), (x, y, z))
            one = chart.one_form((y*z, x**2, y + z**2))
            derivative = one.d()
            self.assertEqual(derivative.degree, 2)
            self.assertEqual((derivative[3] - (2*x - z)).simplify(), 0)
            self.assertEqual((derivative[5] + y).simplify(), 0)
            self.assertEqual((derivative[6] - 1).simplify(), 0)
            self.assertEqual(derivative.d()[7].simplify(), 0)
            self.assertEqual(one.wedge(one)[3].simplify(), 0)
            self.assertEqual(one.star().star()[1].simplify(), y*z)
            self.assertEqual(chart.flat((x, y, z)).sharp()[2].simplify(), z)
            contracted = derivative.interior((x, y, z))[1]
            self.assertEqual((contracted + 2*x*y - 2*y*z).simplify(), 0)

    def test_top_degree_zero_form_crosses_python_boundary(self):
        with fortsym.Arena() as arena:
            x, y, z = [arena.symbol(name) for name in ("top_x", "top_y", "top_z")]
            chart = fortsym.Chart((x, y, z), (x, y, z))
            top = chart.three_form(x + y + z).d()

            self.assertEqual(top.degree, 4)
            self.assertEqual(top[0].simplify(), 0)
            self.assertTrue(top.is_closed)
            self.assertEqual(top.d()[0].simplify(), 0)


if __name__ == "__main__":
    unittest.main()
