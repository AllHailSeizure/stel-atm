from verify_grey_reference import load_cases, run


def test_frozen_reference_matrix_independent():
    result=run()
    assert result["static_points"]==24
    assert result["signed_affine_controls"]==2520
    assert result["nonlinear_reference_controls"]==200
    assert max(result["maximum_relative_residuals"].values())<=1e-10


def test_no_relaxed_frozen_gates():
    cases=load_cases()
    assert cases["static"]["relative_point_gate"]==1e-10
    assert cases["static"]["geometry_relative_gate"]==1e-5
    assert cases["slab"]["relative_gate"]==1e-8
    assert cases["slab"]["zero_reference_absolute_gate"]==1e-14
    assert cases["nonlinear"]["meshes"]==[16,32,64,128]
    assert cases["nonlinear"]["relative_gate"]==1e-4
    assert cases["limb"]["relative_gate"]==1e-8
