.. highlight:: none

.. _Subsec:sseigen:

SSEigen.dat
~~~~~~~~~~~

動的グリーン関数の計算を櫻井・杉浦法のモード
(:ref:`ModPara <Subsec:modpara_ss>` ファイルで ``SSNumQuad`` :math:`>0`)で行った場合に
出力されるファイルです。円の内側にあるグリーン関数の極、すなわち励起状態が重みを持つ固有値と、
その留数(重み)を出力します。以下にファイル例を記載します。

::

    # Sakurai-Sugiura method: poles and residues of the dynamical Green's function
    # center 1.200000000000000e+00 0.000000000000000e+00 radius 1.000000000000000e+00 (frequencies relative to OmegaOrg = -5.387390917445125e+00)
    # SSNumQuad 64 SSNumMoment 16 SSTol 1.000e-12
    # NumEigen 2 Rank 3
    # Re[omega] Im[omega] Re[weight] Im[weight] Energy(=Re[omega]+OmegaOrg)
    3.558475137026891e-01 1.480760326197277e-16 9.937666119064277e+00 -3.190340287301702e-15 -5.031543403742436e+00
    1.791440436343101e+00 -1.557321715240573e-16 1.545455014223144e+00 7.385592124878488e-16 -3.595950481102024e+00

ファイル名
^^^^^^^^^^

-  ##_SSEigen.dat

##はModParaファイル内の[string02]を表します。

ファイル形式
^^^^^^^^^^^^

-  1-5行目: ヘッダ。2行目: 円の中心と半径、および ``OmegaOrg`` の実部。3行目: パラメータ。
   4行目: ``NumEigen`` :math:`[`\ int01\ :math:`]` ``Rank`` :math:`[`\ int02\ :math:`]`

-  6行目以降: :math:`[`\ double01\ :math:`]` :math:`[`\ double02\ :math:`]`
   :math:`[`\ double03\ :math:`]` :math:`[`\ double04\ :math:`]` :math:`[`\ double05\ :math:`]`

パラメータ
^^^^^^^^^^

-  :math:`[`\ int01\ :math:`]`

   **形式 :** int型

   **説明 :** 円の内側に見つかった固有値の数(以降の行数)。

-  :math:`[`\ int02\ :math:`]`

   **形式 :** int型

   **説明 :** Hankel行列の数値ランク。円のすぐ外側にある固有値も数えられます。
   ``SSNumMoment`` に等しい場合は行末に警告が付き、結果は信用できません。

-  :math:`[`\ double01\ :math:`]`, :math:`[`\ double02\ :math:`]`

   **形式 :** double型

   **説明 :** 極の実部と虚部。\ ``OmegaOrg`` の実部から測った周波数で、実部の昇順に出力されます。
   エルミートなハミルトニアンでは虚部は0になるので、その大きさは誤差の目安になります。

-  :math:`[`\ double03\ :math:`]`, :math:`[`\ double04\ :math:`]`

   **形式 :** double型

   **説明 :** 留数
   :math:`\langle \Phi | \hat{B}^\dagger | n \rangle \langle n | \hat{A} | \Phi \rangle`
   (ブラ演算子を指定しない場合は :math:`|\langle n | \hat{A} | \Phi \rangle|^2`)の実部と虚部。
   縮退した固有値では、縮退した状態についての和になります。

-  :math:`[`\ double05\ :math:`]`

   **形式 :** double型

   **説明 :** ハミルトニアンの固有値。\ :math:`[`\ double01\ :math:`]` に ``OmegaOrg`` の実部を加えた値。
