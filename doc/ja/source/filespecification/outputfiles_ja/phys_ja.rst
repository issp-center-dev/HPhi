.. highlight:: none

.. _Subsec:phys:

phys.dat
~~~~~~~~

| (FullDiagでのみ出力)全対角法で計算したエネルギーと物理量を出力します。エネルギーの低い基底エネルギーから順に出力されます。以下にファイル例を記載します。

::

     <H>         <N>        <Sz>       <S2>       <D> 
      -4.814170   0.000000   0.000000  -0.000000   0.590568
      -3.796850   0.000000   0.000000   1.333333   0.423804
     …
     14.489622   0.000000   0.000000   0.000000   2.550240
     14.852520   0.000000   0.000000   0.000000   2.329157

ファイル名
^^^^^^^^^^

``<head>`` は ModPara ファイルの ``CDataFileHead`` で指定する接頭辞です。

-  カノニカルな ``Spin`` 模型で局所スピンが 1/2 を超えるサイトがある場合は、
   ``<head>_phys_2Sz<2Sz>.dat`` になります。末尾は系全体の磁化を2倍した値です。
   例えば ``2Sz = -4`` のとき、既定の接頭辞では ``zvo_phys_2Sz-4.dat`` となります。
   以前の版は、これらのセクターでも ``Nup`` と ``Ndown`` を使った名前を出力していました。
-  Hubbard・tJ・Kondo 模型で粒子数のみを固定した場合は
   ``<head>_phys_Ncond<Ncond>.dat`` です。末尾は入力した伝導電子数 ``Ncond`` です。
   例えば ``Ncond=2`` のとき、既定の接頭辞では ``zvo_phys_Ncond2.dat`` となります。
-  磁化を固定したスピン1/2、粒子数と磁化を固定したスピン付きフェルミオン、
   カノニカルなスピンレスフェルミオンでは ``<head>_phys_Nup<Nup>_Ndown<Ndown>.dat`` です。
-  グランドカノニカル模型では ``<head>_phys.dat`` です。

ファイル形式
^^^^^^^^^^^^

1行目はヘッダで、2行目以降は以下のファイル形式で記載されます。

-  :math:`[`\ double01\ :math:`]` :math:`[`\ double02\ :math:`]`
   :math:`[`\ double03\ :math:`]` :math:`[`\ double04\ :math:`]`
   :math:`[`\ double05\ :math:`]`

パラメータ
^^^^^^^^^^

-  :math:`[`\ double01\ :math:`]`

   **形式 :** double型

   **説明 :** ハミルトニアンの期待値(エネルギー)\ :math:`\langle \mathcal{H}\rangle`\ 。

-  :math:`[`\ double02\ :math:`]`

   **形式 :** double型

   **説明 :** 粒子数の期待値\ :math:`\langle {n}\rangle`\ 。

-  :math:`[`\ double03\ :math:`]`

   **形式 :** double型

   **説明 :** スピンのz成分の期待値\ :math:`\langle S_z\rangle`\ 。

-  :math:`[`\ double04\ :math:`]`

   **形式 :** double型

   **説明 :** スピンの2乗の期待値\ :math:`\langle  S^2\rangle`\ 。

-  :math:`[`\ double05\ :math:`]`

   **形式 :** double型

   **説明 :** ダブロン
   :math:`\frac{1}{N_s} \sum_{i}\langle n_{i\uparrow}n_{i\downarrow}\rangle`
   (ただし :math:`N_s`\ はサイト数)。

.. raw:: latex

   \newpage
