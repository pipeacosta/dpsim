/* Author: Christoph Wirtz <christoph.wirtz@fgh-ma.de>
 * SPDX-FileCopyrightText: 2025 FGH e.V.
 * SPDX-License-Identifier: MPL-2.0
 */

#include <stdexcept>

#include <dpsim-models/DP/DP_Ph1_PiLine.h>

using namespace CPS;

DP::Ph1::PiLine::PiLine(String uid, String name, Logger::Level logLevel)
    : Base::Ph1::PiLine(mAttributes),
      CompositePowerComp<Complex>(uid, name, true, true, logLevel) {
  // Do not create a virtual node unconditionally.
  //
  // createSubComponents() decides whether one is actually required:
  //   R > 0 && L > 0 -> one virtual node
  //   otherwise       -> direct single series element, no virtual node
  setVirtualNodeNumber(0);
  setTerminalNumber(2);

  SPDLOG_LOGGER_INFO(mSLog, "Create {} {}", this->type(), name);
  **mIntfVoltage = MatrixComp::Zero(1, 1);
  **mIntfCurrent = MatrixComp::Zero(1, 1);
}

///DEPRECATED: Remove method
SimPowerComp<Complex>::Ptr DP::Ph1::PiLine::clone(String name) {
  auto copy = PiLine::make(name, mLogLevel);
  copy->setParameters(**mSeriesRes, **mSeriesInd, **mParallelCap,
                      **mParallelCond);
  return copy;
}

void DP::Ph1::PiLine::createSubComponents() {
  if (mSubCompCreated)
    return;
  mSubCompCreated = true;

  const bool hasSeriesResistance = **mSeriesRes > 0.;
  const bool hasSeriesInductance = **mSeriesInd > 0.;

  if (!hasSeriesResistance && !hasSeriesInductance) {
    throw std::invalid_argument(
        "PiLine cannot create MNA series branch with R=0 and L=0");
  }

  // By default there is always a small conductance to ground to
  // avoid problems with floating nodes.
  Real defaultParallelCond = 1e-6;
  **mParallelCond =
      (**mParallelCond > 0) ? **mParallelCond : defaultParallelCond;

  if (hasSeriesResistance && hasSeriesInductance) {
    setVirtualNodeNumber(1);

    mSubSeriesResistor =
        std::make_shared<DP::Ph1::Resistor>(**mName + "_res", mLogLevel);
    mSubSeriesResistor->setParameters(**mSeriesRes);
    mSubSeriesResistor->connect({mTerminals[0]->node(), mVirtualNodes[0]});
    addMNASubComponent(mSubSeriesResistor,
                       MNA_SUBCOMP_TASK_ORDER::TASK_BEFORE_PARENT,
                       MNA_SUBCOMP_TASK_ORDER::TASK_BEFORE_PARENT, false);

    mSubSeriesInductor =
        std::make_shared<DP::Ph1::Inductor>(**mName + "_ind", mLogLevel);
    mSubSeriesInductor->setParameters(**mSeriesInd);
    mSubSeriesInductor->connect({mVirtualNodes[0], mTerminals[1]->node()});
    addMNASubComponent(mSubSeriesInductor,
                       MNA_SUBCOMP_TASK_ORDER::TASK_BEFORE_PARENT,
                       MNA_SUBCOMP_TASK_ORDER::TASK_BEFORE_PARENT, true);
  } else if (hasSeriesInductance) {
    // Purely inductive series branch (R = 0).
    // No virtual node and no zero-ohm resistor.
    mSubSeriesInductor =
        std::make_shared<DP::Ph1::Inductor>(**mName + "_ind", mLogLevel);
    mSubSeriesInductor->setParameters(**mSeriesInd);
    mSubSeriesInductor->connect(
        {mTerminals[0]->node(), mTerminals[1]->node()});
    addMNASubComponent(mSubSeriesInductor,
                       MNA_SUBCOMP_TASK_ORDER::TASK_BEFORE_PARENT,
                       MNA_SUBCOMP_TASK_ORDER::TASK_BEFORE_PARENT, true);
  } else {
    // Purely resistive series branch (L = 0).
    // No virtual node and no zero-henry inductor.
    mSubSeriesResistor =
        std::make_shared<DP::Ph1::Resistor>(**mName + "_res", mLogLevel);
    mSubSeriesResistor->setParameters(**mSeriesRes);
    mSubSeriesResistor->connect(
        {mTerminals[0]->node(), mTerminals[1]->node()});
    addMNASubComponent(mSubSeriesResistor,
                       MNA_SUBCOMP_TASK_ORDER::TASK_BEFORE_PARENT,
                       MNA_SUBCOMP_TASK_ORDER::TASK_BEFORE_PARENT, false);
  }

  mSubParallelResistor0 =
      std::make_shared<DP::Ph1::Resistor>(**mName + "_con0", mLogLevel);
  mSubParallelResistor0->setParameters(2. / **mParallelCond);
  mSubParallelResistor0->connect(
      SimNode::List{SimNode::GND, mTerminals[0]->node()});
  addMNASubComponent(mSubParallelResistor0,
                     MNA_SUBCOMP_TASK_ORDER::TASK_BEFORE_PARENT,
                     MNA_SUBCOMP_TASK_ORDER::TASK_BEFORE_PARENT, false);

  mSubParallelResistor1 =
      std::make_shared<DP::Ph1::Resistor>(**mName + "_con1", mLogLevel);
  mSubParallelResistor1->setParameters(2. / **mParallelCond);
  mSubParallelResistor1->connect(
      SimNode::List{SimNode::GND, mTerminals[1]->node()});
  addMNASubComponent(mSubParallelResistor1,
                     MNA_SUBCOMP_TASK_ORDER::TASK_BEFORE_PARENT,
                     MNA_SUBCOMP_TASK_ORDER::TASK_BEFORE_PARENT, false);

  if (**mParallelCap > 0) {
    mSubParallelCapacitor0 =
        std::make_shared<DP::Ph1::Capacitor>(**mName + "_cap0", mLogLevel);
    mSubParallelCapacitor0->setParameters(**mParallelCap / 2.);
    mSubParallelCapacitor0->connect(
        SimNode::List{SimNode::GND, mTerminals[0]->node()});
    addMNASubComponent(mSubParallelCapacitor0,
                       MNA_SUBCOMP_TASK_ORDER::TASK_BEFORE_PARENT,
                       MNA_SUBCOMP_TASK_ORDER::TASK_BEFORE_PARENT, true);

    mSubParallelCapacitor1 =
        std::make_shared<DP::Ph1::Capacitor>(**mName + "_cap1", mLogLevel);
    mSubParallelCapacitor1->setParameters(**mParallelCap / 2.);
    mSubParallelCapacitor1->connect(
        SimNode::List{SimNode::GND, mTerminals[1]->node()});
    addMNASubComponent(mSubParallelCapacitor1,
                       MNA_SUBCOMP_TASK_ORDER::TASK_BEFORE_PARENT,
                       MNA_SUBCOMP_TASK_ORDER::TASK_BEFORE_PARENT, true);
  }
}

void DP::Ph1::PiLine::initializeParentFromNodesAndTerminals(Real frequency) {
  // Static calculation
  const Real omega = 2. * PI * frequency;
  const Complex impedance = {**mSeriesRes, omega * **mSeriesInd};

  if (std::abs(impedance) == 0.) {
    throw std::runtime_error(
        "PiLine initialization encountered zero series impedance");
  }

  (**mIntfVoltage)(0, 0) = initialSingleVoltage(1) - initialSingleVoltage(0);
  (**mIntfCurrent)(0, 0) = (**mIntfVoltage)(0, 0) / impedance;

  // Initialization of virtual node only for the R+L representation
  if (hasVirtualNodes()) {
    mVirtualNodes[0]->setInitialVoltage(initialSingleVoltage(0) +
                                        (**mIntfCurrent)(0, 0) * **mSeriesRes);

    SPDLOG_LOGGER_INFO(
        mSLog,
        "\n--- Initialization from powerflow ---"
        "\nVoltage across: {:s}"
        "\nCurrent: {:s}"
        "\nTerminal 0 voltage: {:s}"
        "\nTerminal 1 voltage: {:s}"
        "\nVirtual Node 1 voltage: {:s}"
        "\n--- Initialization from powerflow finished ---",
        Logger::phasorToString((**mIntfVoltage)(0, 0)),
        Logger::phasorToString((**mIntfCurrent)(0, 0)),
        Logger::phasorToString(initialSingleVoltage(0)),
        Logger::phasorToString(initialSingleVoltage(1)),
        Logger::phasorToString(mVirtualNodes[0]->initialSingleVoltage()));
  } else {
    SPDLOG_LOGGER_INFO(
        mSLog,
        "\n--- Initialization from powerflow ---"
        "\nVoltage across: {:s}"
        "\nCurrent: {:s}"
        "\nTerminal 0 voltage: {:s}"
        "\nTerminal 1 voltage: {:s}"
        "\nSeries representation: direct {}"
        "\n--- Initialization from powerflow finished ---",
        Logger::phasorToString((**mIntfVoltage)(0, 0)),
        Logger::phasorToString((**mIntfCurrent)(0, 0)),
        Logger::phasorToString(initialSingleVoltage(0)),
        Logger::phasorToString(initialSingleVoltage(1)),
        mSubSeriesInductor ? "inductor" : "resistor");
  }
}

void DP::Ph1::PiLine::mnaParentAddPreStepDependencies(
    AttributeBase::List &prevStepDependencies,
    AttributeBase::List &attributeDependencies,
    AttributeBase::List &modifiedAttributes) {
  // add pre-step dependencies of component itself
  prevStepDependencies.push_back(mIntfCurrent);
  prevStepDependencies.push_back(mIntfVoltage);
  modifiedAttributes.push_back(mRightVector);
}

void DP::Ph1::PiLine::mnaParentPreStep(Real time, Int timeStepCount) {
  // pre-step of component itself
  this->mnaApplyRightSideVectorStamp(**mRightVector);
}

void DP::Ph1::PiLine::mnaParentAddPostStepDependencies(
    AttributeBase::List &prevStepDependencies,
    AttributeBase::List &attributeDependencies,
    AttributeBase::List &modifiedAttributes,
    Attribute<Matrix>::Ptr &leftVector) {
  // add post-step dependencies of component itself
  attributeDependencies.push_back(leftVector);
  modifiedAttributes.push_back(mIntfVoltage);
  modifiedAttributes.push_back(mIntfCurrent);
}

void DP::Ph1::PiLine::mnaParentPostStep(Real time, Int timeStepCount,
                                        Attribute<Matrix>::Ptr &leftVector) {
  // post-step of component itself
  this->mnaUpdateVoltage(**leftVector);
  this->mnaUpdateCurrent(**leftVector);
}

void DP::Ph1::PiLine::mnaCompUpdateVoltage(const Matrix &leftVector) {
  (**mIntfVoltage)(0, 0) = 0;
  if (terminalNotGrounded(1))
    (**mIntfVoltage)(0, 0) =
        Math::complexFromVectorElement(leftVector, matrixNodeIndex(1));
  if (terminalNotGrounded(0))
    (**mIntfVoltage)(0, 0) =
        (**mIntfVoltage)(0, 0) -
        Math::complexFromVectorElement(leftVector, matrixNodeIndex(0));
}

void DP::Ph1::PiLine::mnaCompUpdateCurrent(const Matrix &leftVector) {
  if (mSubSeriesInductor) {
    (**mIntfCurrent)(0, 0) = mSubSeriesInductor->intfCurrent()(0, 0);
    return;
  }

  if (mSubSeriesResistor) {
    (**mIntfCurrent)(0, 0) = mSubSeriesResistor->intfCurrent()(0, 0);
    return;
  }

  throw std::runtime_error("PiLine has no valid series subcomponent");
}

// #### Tear Methods ####
MNAInterface::List DP::Ph1::PiLine::mnaTearGroundComponents() {
  MNAInterface::List gndComponents;

  if (mSubParallelResistor0)
    gndComponents.push_back(mSubParallelResistor0);
  if (mSubParallelResistor1)
    gndComponents.push_back(mSubParallelResistor1);

  if (**mParallelCap > 0) {
    if (mSubParallelCapacitor0)
      gndComponents.push_back(mSubParallelCapacitor0);
    if (mSubParallelCapacitor1)
      gndComponents.push_back(mSubParallelCapacitor1);
  }

  return gndComponents;
}

void DP::Ph1::PiLine::mnaTearInitialize(Real omega, Real timeStep) {
  if (mSubSeriesResistor) {
    mSubSeriesResistor->mnaTearSetIdx(mTearIdx);
    mSubSeriesResistor->mnaTearInitialize(omega, timeStep);
  }
  if (mSubSeriesInductor) {
    mSubSeriesInductor->mnaTearSetIdx(mTearIdx);
    mSubSeriesInductor->mnaTearInitialize(omega, timeStep);
  }
}

void DP::Ph1::PiLine::mnaTearApplyMatrixStamp(SparseMatrixRow &tearMatrix) {
  if (mSubSeriesResistor)
    mSubSeriesResistor->mnaTearApplyMatrixStamp(tearMatrix);
  if (mSubSeriesInductor)
    mSubSeriesInductor->mnaTearApplyMatrixStamp(tearMatrix);
}

void DP::Ph1::PiLine::mnaTearApplyVoltageStamp(Matrix &voltageVector) {
  if (mSubSeriesInductor)
    mSubSeriesInductor->mnaTearApplyVoltageStamp(voltageVector);
}

void DP::Ph1::PiLine::mnaTearPostStep(Complex voltage, Complex current) {
  if (mSubSeriesInductor) {
    mSubSeriesInductor->mnaTearPostStep(voltage - current * **mSeriesRes,
                                        current);
    (**mIntfCurrent)(0, 0) = mSubSeriesInductor->intfCurrent()(0, 0);
  } else if (mSubSeriesResistor) {
    mSubSeriesResistor->mnaTearPostStep(voltage, current);
    (**mIntfCurrent)(0, 0) = current;
  }
}
