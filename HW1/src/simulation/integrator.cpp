#include "integrator.h"
#include <iostream>

#include <vector>
namespace simulation {
// Factory
std::unique_ptr<Integrator> IntegratorFactory::CreateIntegrator(IntegratorType type) {
    switch (type) {
        case simulation::IntegratorType::ExplicitEuler:
            return std::make_unique<ExplicitEulerIntegrator>();
        case simulation::IntegratorType::ImplicitEuler:
            return std::make_unique<ImplicitEulerIntegrator>();
        case simulation::IntegratorType::MidpointEuler:
            return std::make_unique<MidpointEulerIntegrator>();
        case simulation::IntegratorType::RungeKuttaFourth:
            return std::make_unique<RungeKuttaFourthIntegrator>();
        default:
            throw std::invalid_argument("TerrainFactory::CreateTerrain : invalid TerrainType");
            break;
    }
    return nullptr;
}

//
// ExplicitEulerIntegrator
//

IntegratorType ExplicitEulerIntegrator::getType() { return IntegratorType::ExplicitEuler; }

void ExplicitEulerIntegrator::integrate(MassSpringSystem& particleSystem) {
    // TODO#4-1: Integrate position and velocity
    //   1. Integrate position using current velocity.
    //   2. Integrate velocity using current acceleration.
    //   3. Clear force
    // Note:
    //   1. You should do this first because it is very simple. Then you can check whether your collision is correct or
    //   not.
    //   2. See functions in `particle.h` if you don't know how to access data.
    //   3. You can access data and function in particleSystem.elevatorTerrain
    //   4. Review "ODE_basics.pptx" from p.15 - p.16
   
    //===========================================================================================================================
    float dt = particleSystem.deltaTime;

    Jelly* jelly = particleSystem.getJellyPointer(0);
    int numParticles = jelly->getParticleNum();

    for (int i = 0; i < numParticles; i++) {
        Particle& p = jelly->getParticle(i);

        Eigen::Vector3f pos = p.getPosition();
        Eigen::Vector3f vel = p.getVelocity();
        Eigen::Vector3f force = p.getForce();

        float mass = p.getMass();
        Eigen::Vector3f acceleration = force / mass;

        Eigen::Vector3f newPos = pos + vel * dt;
        Eigen::Vector3f newVel = vel + acceleration * dt;

        p.setPosition(newPos);
        p.setVelocity(newVel);
        p.setForce(Eigen::Vector3f::Zero());
    }

    //================================================================================
    // Elevator 
    auto elevator = particleSystem.elevatorTerrain;
    static float elevatorVelocityY = 1.0f;  // up & down velocity

    Eigen::Vector3f pos = elevator->getPosition();
    float minY = 1.0f;
    float maxY = 5.0f;

    // elevator reverse
    if (pos.y() >= maxY) {
        elevatorVelocityY = -1.0f;
    } else if (pos.y() <= minY) {
        elevatorVelocityY = 1.0f;
    }

    // update place & velocity
    Eigen::Vector3f velocity(0.0f, elevatorVelocityY, 0.0f);
    elevator->setVelocity(velocity);
    elevator->addPosition(velocity * dt);
    elevator->setForce(Eigen::Vector3f::Zero());
}

//
// ImplicitEulerIntegrator
//

IntegratorType ImplicitEulerIntegrator::getType() { return IntegratorType::ImplicitEuler; }

void ImplicitEulerIntegrator::integrate(MassSpringSystem& particleSystem) {
    // TODO#4-2: Integrate position and velocity
    //   1. Backup original particles' data.
    //   2. Integrate position and velocity using explicit euler to get Xn+1.
    //   3. Compute refined Xn+1 and Vn+1 using (1.) and (2.).
    // Note:
    //   1. Use `MassSpringSystem::computeJellyForce`and `MassSpringSystem::computeElevatorForce`
    //      with modified position and velocity to get Xn+1.
    //   2. See functions in `particle.h` if you don't know how to access data.
    //   3. You can access data and function in particleSystem.elevatorTerrain
    //   4. Remember to reset particleSystem.elevatorCounter back to the original state
    //   5. Review "ODE_implicit.pptx" from p.18 - p.19
    //=============================================================================================//
    float dt = particleSystem.deltaTime;
    Jelly* jelly = particleSystem.getJellyPointer(0);
    int numParticles = jelly->getParticleNum();


    std::vector<Eigen::Vector3f> origPositions(numParticles);
    std::vector<Eigen::Vector3f> origVelocities(numParticles);

    for (int i = 0; i < numParticles; ++i) {
        Particle& p = jelly->getParticle(i);
        origPositions[i] = p.getPosition();
        origVelocities[i] = p.getVelocity();
    }

    // Explicit Euler 
    for (int i = 0; i < numParticles; ++i) {
        Particle& p = jelly->getParticle(i);

        float mass = p.getMass();
        Eigen::Vector3f force = p.getForce();
        Eigen::Vector3f acceleration = force / mass;

        Eigen::Vector3f predVel = p.getVelocity() + dt * acceleration;
        Eigen::Vector3f predPos = p.getPosition() + dt * p.getVelocity();

        p.setVelocity(predVel);
        p.setPosition(predPos);
        p.setForce(Eigen::Vector3f::Zero());
    }

    int originalElevatorCounter = particleSystem.elevatorCounter;
    particleSystem.computeJellyForce(*jelly);
    particleSystem.computeElevatorForce();
    particleSystem.elevatorCounter = originalElevatorCounter;

    
    for (int i = 0; i < numParticles; ++i) {
        Particle& p = jelly->getParticle(i);
        float mass = p.getMass();
        Eigen::Vector3f newForce = p.getForce();
        Eigen::Vector3f newAcceleration = newForce / mass;

        Eigen::Vector3f newVel = origVelocities[i] + dt * newAcceleration;
        Eigen::Vector3f newPos = origPositions[i] + dt * newVel;

        p.setVelocity(newVel);
        p.setPosition(newPos);
        p.setForce(Eigen::Vector3f::Zero());
    }

    // Elevator 
    auto elevator = particleSystem.elevatorTerrain;
    static float elevatorVelocityY = 6.0f;  // up & down velocity

    Eigen::Vector3f pos = elevator->getPosition();
    float minY = 1.0f;
    float maxY = 10.0f;

    
    if (pos.y() >= maxY) {
        elevatorVelocityY = -3.0f;
    } else if (pos.y() <= minY) {
        elevatorVelocityY = 3.0f;
    }

    Eigen::Vector3f velocity(0.0f, elevatorVelocityY, 0.0f);
    elevator->setVelocity(velocity);
    elevator->addPosition(velocity * dt);
    elevator->setForce(Eigen::Vector3f::Zero());

}

//
// MidpointEulerIntegrator
//

IntegratorType MidpointEulerIntegrator::getType() { return IntegratorType::MidpointEuler; }

void MidpointEulerIntegrator::integrate(MassSpringSystem& particleSystem) {
    // TODO#4-3: Integrate position and velocity
    //   1. Backup original particles' data.
    //   2. Integrate position and velocity using explicit euler to get Xn+1.
    //   3. Compute refined Xn+1 using (1.) and (2.).
    // Note:
    //   1. Use `MassSpringSystem::computeJellyForce`and `MassSpringSystem::computeElevatorForce`
    //      with modified position and velocity to get Xn+1.
    //   2. See functions in `particle.h` if you don't know how to access data.
    //   3. You can access data and function in particleSystem.elevatorTerrain
    //   4. Remember to reset particleSystem.elevatorCounter back to the original state
    //   5. Review "ODE_basics.pptx" from p.18 - p.19
    
    
    float dt = particleSystem.deltaTime;
    Jelly* jelly = particleSystem.getJellyPointer(0);
    int numParticles = jelly->getParticleNum();

    
    std::vector<Eigen::Vector3f> origPositions(numParticles);
    std::vector<Eigen::Vector3f> origVelocities(numParticles);

    for (int i = 0; i < numParticles; ++i) {
        Particle& p = jelly->getParticle(i);
        origPositions[i] = p.getPosition();
        origVelocities[i] = p.getVelocity();
    }

    // midpoint
    for (int i = 0; i < numParticles; ++i) {
        Particle& p = jelly->getParticle(i);

        float mass = p.getMass();
        Eigen::Vector3f acceleration = p.getForce() / mass;

        // predict the midpoint
        Eigen::Vector3f midVel = p.getVelocity() + 0.5f * dt * acceleration;
        Eigen::Vector3f midPos = p.getPosition() + 0.5f * dt * p.getVelocity();

        p.setVelocity(midVel);
        p.setPosition(midPos);
        p.setForce(Eigen::Vector3f::Zero());
    }

    
    int originalElevatorCounter = particleSystem.elevatorCounter;
    particleSystem.computeJellyForce(*jelly);
    particleSystem.computeElevatorForce();
    particleSystem.elevatorCounter = originalElevatorCounter;

    
    for (int i = 0; i < numParticles; ++i) {
        Particle& p = jelly->getParticle(i);
        float mass = p.getMass();
        Eigen::Vector3f acc = p.getForce() / mass;

        Eigen::Vector3f newVel = origVelocities[i] + dt * acc;
        Eigen::Vector3f newPos = origPositions[i] + dt * (origVelocities[i] + 0.5f * dt * acc);

        p.setVelocity(newVel);
        p.setPosition(newPos);
        p.setForce(Eigen::Vector3f::Zero());
    }
    
    
    // Elevator
    auto elevator = particleSystem.elevatorTerrain;
    static float elevatorVelocityY = 6.0f;  // up & down velocity

    Eigen::Vector3f pos = elevator->getPosition();
    float minY = 1.0f;
    float maxY = 10.0f;

    if (pos.y() >= maxY) {
        elevatorVelocityY = -3.0f;
    } else if (pos.y() <= minY) {
        elevatorVelocityY = 3.0f;
    }

    Eigen::Vector3f velocity(0.0f, elevatorVelocityY, 0.0f);
    elevator->setVelocity(velocity);
    elevator->addPosition(velocity * dt);
    elevator->setForce(Eigen::Vector3f::Zero());
}

//
// RungeKuttaFourthIntegrator
//

IntegratorType RungeKuttaFourthIntegrator::getType() { return IntegratorType::RungeKuttaFourth; }

void RungeKuttaFourthIntegrator::integrate(MassSpringSystem& particleSystem) {
    struct StateStep {
        Eigen::Vector3f deltaVel;
        Eigen::Vector3f deltaPos;
    };
    // TODO#4-4: Integrate velocity and acceleration
    //   1. Backup original particles' data.
    //   2. Compute k1, k2, k3, k4
    //   3. Compute refined Xn+1 using (1.) and (2.).
    // Note:
    //   1. Use `MassSpringSystem::computeJellyForce`and `MassSpringSystem::computeElevatorForce`
    //      with modified position and velocity to get Xn+1.
    //   2. See functions in `particle.h` if you don't know how to access data.
    //   3. You can access data and function in particleSystem.elevatorTerrain
    //   4. Remember to reset particleSystem.elevatorCounter back to the original state
    //   5. StateStep struct is just a hint, you can use whatever you want.
    //   6. Review "ODE_basics.pptx" from p.21
    float dt = particleSystem.deltaTime;
    
    Jelly* jelly = particleSystem.getJellyPointer(0);
    int numParticles = jelly->getParticleNum();

    
    std::vector<Eigen::Vector3f> origPositions(numParticles);
    std::vector<Eigen::Vector3f> origVelocities(numParticles);
    for (int i = 0; i < numParticles; ++i) {
        Particle& p = jelly->getParticle(i);
        origPositions[i] = p.getPosition();
        origVelocities[i] = p.getVelocity();
    }

    // initial RK4 
    std::vector<Eigen::Vector3f> k1_pos(numParticles), k1_vel(numParticles);
    std::vector<Eigen::Vector3f> k2_pos(numParticles), k2_vel(numParticles);
    std::vector<Eigen::Vector3f> k3_pos(numParticles), k3_vel(numParticles);
    std::vector<Eigen::Vector3f> k4_pos(numParticles), k4_vel(numParticles);

    // Compute k1 using original state
    
    for (int i = 0; i < numParticles; ++i) {
        Particle& p = jelly->getParticle(i);
        float mass = p.getMass();
        // k1 for position is current velocity
        k1_pos[i] = p.getVelocity();
        // k1 for velocity is acceleration from current force
        k1_vel[i] = p.getForce() / mass;
    }

    // Compute k2
    
    for (int i = 0; i < numParticles; ++i) {
        Particle& p = jelly->getParticle(i);
        float mass = p.getMass();
        
        Eigen::Vector3f predPos = origPositions[i] + (dt / 2.0f) * k1_pos[i];
        Eigen::Vector3f predVel = origVelocities[i] + (dt / 2.0f) * k1_vel[i];
        p.setPosition(predPos);
        p.setVelocity(predVel);
        p.setForce(Eigen::Vector3f::Zero());
    }
    
    int savedElevatorCounter = particleSystem.elevatorCounter;
    particleSystem.computeJellyForce(*jelly);
    particleSystem.computeElevatorForce();
    particleSystem.elevatorCounter = savedElevatorCounter;

    
    for (int i = 0; i < numParticles; ++i) {
        Particle& p = jelly->getParticle(i);
        float mass = p.getMass();
        k2_pos[i] = p.getVelocity();
        k2_vel[i] = p.getForce() / mass;
    }

    // Compute k3
    
    for (int i = 0; i < numParticles; ++i) {
        Particle& p = jelly->getParticle(i);
        float mass = p.getMass();
        Eigen::Vector3f predPos = origPositions[i] + (dt / 2.0f) * k2_pos[i];
        Eigen::Vector3f predVel = origVelocities[i] + (dt / 2.0f) * k2_vel[i];
        p.setPosition(predPos);
        p.setVelocity(predVel);
        p.setForce(Eigen::Vector3f::Zero());
    }
    particleSystem.computeJellyForce(*jelly);
    particleSystem.computeElevatorForce();
    particleSystem.elevatorCounter = savedElevatorCounter;
    for (int i = 0; i < numParticles; ++i) {
        Particle& p = jelly->getParticle(i);
        float mass = p.getMass();
        k3_pos[i] = p.getVelocity();
        k3_vel[i] = p.getForce() / mass;
    }

    
    // Compute k4
    
    for (int i = 0; i < numParticles; ++i) {
        Particle& p = jelly->getParticle(i);
        float mass = p.getMass();
        Eigen::Vector3f predPos = origPositions[i] + dt * k3_pos[i];
        Eigen::Vector3f predVel = origVelocities[i] + dt * k3_vel[i];
        p.setPosition(predPos);
        p.setVelocity(predVel);
        p.setForce(Eigen::Vector3f::Zero());
    }
    particleSystem.computeJellyForce(*jelly);
    particleSystem.computeElevatorForce();
    particleSystem.elevatorCounter = savedElevatorCounter;
    for (int i = 0; i < numParticles; ++i) {
        Particle& p = jelly->getParticle(i);
        float mass = p.getMass();
        k4_pos[i] = p.getVelocity();
        k4_vel[i] = p.getForce() / mass;
    }

    
    // Combine to get new state
    // x_{n+1} = x_n + dt/6*(k1_x + 2*k2_x + 2*k3_x + k4_x)
    for (int i = 0; i < numParticles; ++i) {
        Particle& p = jelly->getParticle(i);
        Eigen::Vector3f newPos =
            origPositions[i] + (dt / 6.0f) * (k1_pos[i] + 2.0f * k2_pos[i] + 2.0f * k3_pos[i] + k4_pos[i]);
        Eigen::Vector3f newVel =
            origVelocities[i] + (dt / 6.0f) * (k1_vel[i] + 2.0f * k2_vel[i] + 2.0f * k3_vel[i] + k4_vel[i]);
        p.setPosition(newPos);
        p.setVelocity(newVel);
        p.setForce(Eigen::Vector3f::Zero());
    }
    

    // Elevator
    auto elevator = particleSystem.elevatorTerrain;
    static float elevatorVelocityY = 6.0f;  // up & down velocity

    Eigen::Vector3f pos = elevator->getPosition();
    float minY = 1.0f;
    float maxY = 10.0f;

    if (pos.y() >= maxY) {
        elevatorVelocityY = -3.0f;
    } else if (pos.y() <= minY) {
        elevatorVelocityY = 3.0f;
    }

    Eigen::Vector3f velocity(0.0f, elevatorVelocityY, 0.0f);
    elevator->setVelocity(velocity);
    elevator->addPosition(velocity * dt);
    elevator->setForce(Eigen::Vector3f::Zero());



}
}  // namespace simulation
