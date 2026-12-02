.. highlight:: none

.. _Subsec:spectrumvec:

SpectrumVec指定ファイル
~~~~~~~~~~~~~~~~~~~~~~~

スペクトル計算用の入力ファイルのヘッダを指定します。
ファイル名およびファイル形式は以下の通りです(ファイル形式はeigenvec.datと同様です)。
ファイルデータはバイナリ形式です。

ファイル名
^^^^^^^^^^

-  ##\_rank\_$$.dat

## はnamelistの ``SpectrumVec`` で指定した接頭辞、$$ はランク番号です。

.. _fulldiag-spectrum:

FullDiagの1つの固有状態からスペクトルを求める
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

1. 1プロセスのLAPACK（``CalcType 2``、``Solver 0``）で、CalcModに
   ``OutputEigenVec 1`` と ``CalcSpec 0`` を指定します。出力名が既定値の場合、
   基底状態のベクトルは ``output/zvo_eigenvec_0_rank_0.dat`` に保存されます。
2. 同じハミルトニアンでCalcModを ``CalcSpec 1`` に変更します。namelistに
   ``SpectrumVec zvo_eigenvec_0`` と、測定する演算子の ``PairExcitation`` または
   ``SingleExcitation`` ファイルを指定します。接頭辞の末尾の番号を変えると、
   保存した別の固有状態を選択できます。
3. ModParaに ``OmegaMin`` と ``OmegaMax`` の両方を指定し、``NOmega`` で周波数点の数を決めます。
   選んだ固有状態を励起エネルギーの基準にするには、その固有エネルギーを ``OmegaOrg`` の実部、
   幅を虚部に指定します。例えば ``OmegaOrg -0.75 0.1``、``OmegaMin 0``、
   ``OmegaMax 2``、``NOmega 4`` で、相対周波数は0、0.5、1、1.5です。

固有状態の計算とスペクトルの計算で各1回、``HPhi -e namelist.def`` を実行します。
結果は ``output/zvo_DynamicalGreen.dat`` に出力されます。Standardモードでは初回に
``method = "FullDiag"`` と ``EigenVecIO = "out"``、2回目に ``CalcSpec = "Normal"``
と計算したい ``SpectrumType`` を指定します。Standardモードが生成するModParaには周波数の両端が入ります。

ファイル形式
^^^^^^^^^^^^

スペクトル計算では :ref:`eigenvec.dat <Subsec:eigenvec>` と同じバイナリ形式を、次の順序で読み込みます。

1. 保存時のステップ数（``int``、FullDiagでは0）。
2. ベクトルの次元 :math:`D` （``unsigned long int``）。
3. ``complex double`` 型の :math:`D+1` 個の値。要素1から :math:`D` が固有ベクトルの成分で、要素0は未使用です。

.. raw:: latex

   \newpage
