.. highlight:: none

.. _Subsec:dynamicalG:

DynamicalGreen.dat
~~~~~~~~~~~~~~~~~~

動的グリーン関数の計算結果を出力します。ファイル名およびファイル形式は以下の通りです。

ファイル名
^^^^^^^^^^

-  ##\_DynamicalGreen.dat

##はModParaファイル内の[string02]で指定されるヘッダを表します。

有限温度の固有状態ループおよび multiple-operator / multiple-bra モード
(\ :ref:`ModPara <Subsec:modpara>`\ ファイルの\ ``SpectrumLoopExct``\ 、
``SpectrumNumOp``\ 、\ ``SpectrumNumBra``\ )を有効にすると、
``(固有状態, ket 演算子, bra)``\ の組み合わせごとに1つのファイルが出力され、
0始まりの添字がファイル名に付与されます。

-  ##\_DynamicalGreen\_\ *idx*\ .dat — 固有状態 *idx*\ (\ ``SpectrumLoopExct``\ )。

-  ##\_DynamicalGreen\_\ *idx*\ \_\ *op*\ .dat — 固有状態 *idx*\ 、ket 演算子セット
   *op*\ (\ ``SpectrumNumOp``\ )。

-  ##\_DynamicalGreen\_\ *idx*\ \_\ *op*\ \_\ *bra*\ .dat — 固有状態 *idx*\ 、
   ket 演算子セット *op*\ 、bra 演算子セット *bra*\ (\ ``SpectrumNumBra``\ )。

以下のファイル形式はこれらすべての変種で共通です。

``SpectrumProjectWindow``\ :math:`>0`\ (射影つきスペクトル)のときは、スペクトルは窓の中の
固有状態と直交する部分だけを含み、取り除いた項は次のファイルに出力されます。

-  ##\_ProjectedWeight\_\ *idx*\ \_\ *op*\ \_\ *bra*\ .dat — 固有状態 *idx* の窓の中の各固有状態
   :math:`m`\ について1行 ``m  E_m  Re(w)  Im(w)``\ 。ここで
   :math:`w=\langle m|B|idx\rangle^{*}\langle m|A|idx\rangle`\ です。元のスペクトルは
   :math:`G(z)=G_Q(z)+\sum_m w/(z-E_m)`\ で、\ :math:`z`\ は固有状態 *idx* のずらしを含む振動数

   .. math::

      z = E_{idx} + [\text{double01}] + i\,([\text{double02}] + \eta)

   です。\ :math:`\eta`\ は計算で使うずらし ``OmegaOrg`` の虚部で、\ ``OmegaOrg`` の虚部と
   ``OmegaIm`` の和です。どちらも指定しないときは
   :math:`\mathrm{Re}(`\ ``OmegaMax``\ :math:`-`\ ``OmegaMin``\ :math:`)/N_{\omega}`\ です。固有状態の
   ループが\ :math:`E_{idx}`\ で置き換えるのは ``OmegaOrg`` の実部だけで、[double01]、[double02]
   は\ :math:`\eta`\ を含みません。

ファイル形式
^^^^^^^^^^^^

-  1行目-:
   :math:`[`\ double01\ :math:`]`  :math:`[`\ double02\ :math:`]`  :math:`[`\ double03\ :math:`]`  :math:`[`\ double04\ :math:`]`

パラメータ
^^^^^^^^^^

-  :math:`[`\ double01\ :math:`]`, :math:`[`\ double02\ :math:`]`

   **形式 :** double型

   | **説明 :** 振動数の値を表します。
   | :math:`[`\ double01\ :math:`]`\ が実部、\ :math:`[`\ double02\ :math:`]`\ が虚部を表します。

-  :math:`[`\ double03\ :math:`]`, :math:`[`\ double04\ :math:`]`

   **形式 :** double型

   | **説明 :** 動的グリーン関数の値を表します。
   | :math:`[`\ double03\ :math:`]`\ が実部、\ :math:`[`\ double04\ :math:`]`\ が虚部を表します。

.. raw:: latex

   \newpage
